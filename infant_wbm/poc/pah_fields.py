"""PAH deviation fields on the infant whole-body model (a one-hour run, not a study).

    uv run --no-sync python pah_fields.py prep      # model, healthy reference state, QP template, candidate controls
    uv run --no-sync python pah_fields.py solve     # exact minimal-rerouting QPs (CPU, a pool of processes)
    uv run --no-sync python pah_fields.py train     # per-reaction field network on the whole-body graph (GPU)
    uv run --no-sync python pah_fields.py analyse   # read-outs, figure, NOTE.md

The exact object. The authors' min-norm flux of the female day-1 model is the healthy reference v_ref (unique). A
defect scales the flux of a gene's reactions to r * v_ref (r = 0: closed) and the body reroutes as little as it can:

    min ½‖Δ‖²   s.t.  S Δ = 0,  bounds and coupling of the model at v_ref + Δ,  Δ_j = -(1 - r) v_ref,j  for j in R

Strictly convex, so the deviation field Δ is unique: no choice among alternative optima. Outputs:
$PKU_WBM_DATA/poc/pah_fields_2026-12-07/.
"""

from __future__ import annotations

import json
import os
import pickle
import re
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

DATA = Path(os.environ.get("PKU_WBM_DATA", "~/data/pku_infant_wbm")).expanduser()
RUN = DATA / "poc" / "programme_2026-12-06"
QUICK = DATA / "poc" / "wbm_quick_2026-12-07"
OUT = Path(os.environ.get("PAH_FIELDS_OUT", DATA / "poc" / "pah_fields_2026-12-07"))
PAPER = DATA / "raw" / "infant-WBM-paper"
DOSES = [0.0, 0.02, 0.116, 0.289, 0.5]          # classic, near-null, mild, MHP (results/clinical), half
HELD_DOSE = 0.116
BIG = 1e6 - 1.0
SCALE = 1e-4                                     # signed-log transform of Δ: |Δ| = 1 -> 1, |Δ| = 1e-4 -> 0.075
RESP = 1e-3                                      # a reaction "responds" when |Δ| >= RESP
SUB = os.environ.get("PAH_FIELDS_SUB", "fields")  # "fields_unseen": genes solved after training started


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def tf(delta: np.ndarray) -> np.ndarray:
    return (np.sign(delta) * np.log1p(np.abs(delta) / SCALE) / np.log1p(1 / SCALE)).astype(np.float32)


def field_name(gene: str, r: float, diet: str = "std") -> str:
    return f"{gene}_r{r:g}_{diet}"


# "std": the diet of the reference state (Phe and Tyr uptake already at their limits).
# "open": the diet bounds of the authors' PKU protocol (Phe up to 10, Tyr up to 1.5), so the diet can compensate.
DIETS = {"std": {}, "open": {"Diet_EX_phe_L[d]": -10.0, "Diet_EX_tyr_L[d]": -1.5}}


# ---------------------------------------------------------------- prep

def prep() -> None:
    import scipy.io as sio
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from pku_wbm.build.day_model import create_newborn
    from pku_wbm.build.paper_inputs import infant_wbm_weight
    from pku_wbm.io.matlab import load_mat_model
    from pku_wbm.lp.container import LP, from_model_fixed_whole
    from pku_poc.graph import organ_of
    OUT.mkdir(parents=True, exist_ok=True)
    t = time.time()
    ref = sio.loadmat(PAPER / "results/3_3_Results/female_QP_fluxes_final.mat", squeeze_me=True,
                      struct_as_record=False)["QP"]
    v_ref = np.asarray(ref.v, float)[0]
    names = [str(x) for x in np.asarray(ref.rxns).ravel()]
    base = load_mat_model(PAPER / "models" / "babyGirl.mat")
    cb = create_newborn(base, "female", infant_wbm_weight("female", 1), 1).mm.to_cbmodel("female_day_1")
    if names != [re.sub(r"__dup\d+$", "", r) for r in cb.rxns]:
        raise RuntimeError("reaction order differs from the authors' QP file")
    w = cb.rxn("Whole_body_objective_rxn")
    cb.lb[w] = cb.ub[w] = v_ref[w]
    lp = from_model_fixed_whole(cb, w, float(v_ref[w]))
    n = cb.n_rxns
    assert lp.n_cols == n
    log(f"model and LP built in {time.time() - t:.0f}s: {lp.n_rows:,} rows x {lp.n_cols:,} columns")
    # the reference in the model: how feasible is it?
    lb = np.where(lp.col_lb <= -BIG, -np.inf, lp.col_lb)
    ub = np.where(lp.col_ub >= BIG, np.inf, lp.col_ub)
    ax = lp.A @ v_ref
    viol = dict(bound=float(max(np.max(lb - v_ref), np.max(v_ref - ub), 0.0)),
                row=float(max(np.max(lp.row_lb - ax), np.max(ax - lp.row_ub), 0.0)))
    log(f"reference state: largest bound violation {viol['bound']:.2e}, largest row violation {viol['row']:.2e}")
    # the QP in Δ: 0 is feasible by construction (bounds are clipped to contain it)
    fixed = lp.col_lb == lp.col_ub
    dlb = np.where(fixed, 0.0, np.minimum(lb - v_ref, 0.0))
    dub = np.where(fixed, 0.0, np.maximum(ub - v_ref, 0.0))
    eq = lp.row_lb == lp.row_ub
    rlb = np.where(eq, 0.0, np.minimum(lp.row_lb - ax, 0.0))
    rub = np.where(eq, 0.0, np.maximum(lp.row_ub - ax, 0.0))
    qp = LP(A=lp.A.tocsr(), row_lb=rlb, row_ub=rub, col_lb=dlb, col_ub=dub, obj=np.zeros(n), maximize=False,
            n_rxn=n, qdiag=np.ones(n))
    with open(OUT / "qp_template.pkl", "wb") as fh:
        pickle.dump(qp, fh, protocol=4)
    with open(OUT / "cb_model.pkl", "wb") as fh:
        pickle.dump(cb, fh, protocol=4)
    organs = np.array([organ_of(r) for r in cb.rxns])
    np.savez(OUT / "reference.npz", v_ref=v_ref, rxns=np.array(cb.rxns), organ=organs)
    # genes: reactions by base name (panel of the quick probe), flux in the reference
    panel = json.loads((QUICK / "panel.json").read_text())
    stripped = np.array([r[len(o) + 1:] if o else r for r, o in zip(names, organs)])
    by_base: dict[str, list[int]] = {}
    for i, s in enumerate(stripped):
        by_base.setdefault(s, []).append(i)
    sym = {x["entrez"]: x["name"] for x in panel["genes"]}
    rows = []
    for g in panel["shared"]:
        idx = sorted(i for b in g["base"] for i in by_base.get(b, []))
        if not idx:
            continue
        f = np.abs(v_ref[idx])
        rows.append(dict(entrez=g["entrez"], name=sym.get(g["entrez"], g["entrez"]), base=g["base"], rxns=idx,
                         flux=float(f.sum()), n_active=int((f > 1e-6).sum()),
                         organs=sorted({organs[i] for i in idx if f[idx.index(i)] > 1e-6})))
    (OUT / "genes.json").write_text(json.dumps(rows))
    pah = next(x for x in rows if x["name"] == "PAH")
    log(f"PAH: {len(pah['rxns'])} reactions, reference flux {pah['flux']:.4f} in {pah['organs']}")
    for nm in ("Diet_EX_phe_L[d]", "Diet_EX_tyr_L[d]"):
        i = cb.rxn(nm)
        log(f"{nm}: bounds [{cb.lb[i]:.4g}, {cb.ub[i]:.4g}], reference {v_ref[i]:.4f}")
    act = sorted((x for x in rows if x["flux"] > 1e-3), key=lambda x: -x["flux"])
    log(f"{len(rows)} like-for-like genes, {len(act)} carry flux > 1e-3 in the reference")
    for x in rows:
        if x["name"] in sym.values():
            log(f"  panel {x['name']:6s} flux {x['flux']:.4g}  bases {x['base'][:4]}  organs {x['organs'][:5]}")
    near = [x for x in act if 0.3 <= x["flux"] <= 30]
    log(f"genes with reference flux in [0.3, 30]: {len(near)}")
    for x in near[:60]:
        log(f"  {x['entrez']:>7s} flux {x['flux']:8.3f} n_active {x['n_active']:2d} bases {x['base'][:3]}")


# ---------------------------------------------------------------- solve

_W: dict = {}


def _init() -> None:
    with open(OUT / "qp_template.pkl", "rb") as fh:
        _W["qp"] = pickle.load(fh)
    z = np.load(OUT / "reference.npz")
    _W["v_ref"] = z["v_ref"]
    _W["col"] = {str(r): i for i, r in enumerate(z["rxns"])}


def _solve(task: dict) -> dict:
    from pku_wbm.lp.qp import solve_qp
    qp, v_ref = _W["qp"].copy(), _W["v_ref"]
    J = np.asarray(task["rxns"], int)
    for nm, new_lb in DIETS[task["diet"]].items():
        j = _W["col"][nm]
        qp.col_lb[j] = min(new_lb - v_ref[j], 0.0)
    qp.col_lb[J] = qp.col_ub[J] = -(1.0 - task["r"]) * v_ref[J]
    t = time.time()
    try:
        sol = solve_qp(qp, "clarabel", eps=task.get("eps", 1e-8), time_limit=task.get("limit", 1500.0),
                       inf_bound=None)
    except Exception as e:  # noqa: BLE001
        return dict(name=task["name"], status=f"error: {e!r}", seconds=round(time.time() - t, 1))
    out = dict(name=task["name"], gene=task["gene"], r=task["r"], diet=task["diet"], status=sol.status, raw=sol.raw_status,
               seconds=round(time.time() - t, 1), objective=sol.objective, violation=sol.violation)
    if sol.ok:
        d = np.asarray(sol.x, float)
        np.savez(OUT / SUB / f"{task['name']}.npz", delta=d, rxns_closed=J, r=task["r"], gene=task["gene"], diet=task["diet"],
                 objective=sol.objective, seconds=out["seconds"], forced=float(np.abs((1 - task["r"]) * v_ref[J]).sum()))
        out.update(l2=float(np.linalg.norm(d)), n_resp=int((np.abs(d) >= RESP).sum()))
    return out


def solve(workers: int = 6, deadline_min: float = 27.0, controls: str = "") -> None:
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from multiprocessing import get_context
    (OUT / SUB).mkdir(parents=True, exist_ok=True)
    genes = json.loads((OUT / "genes.json").read_text())
    pah = next(x for x in genes if x["name"] == "PAH")
    diets = [d for d in DIETS if SUB == "fields" or d == "open"]
    tasks = [dict(name=field_name("PAH", r, d), gene="PAH", r=r, diet=d, rxns=pah["rxns"])
             for r in DOSES for d in diets] if SUB == "fields" else []
    by_n = {x["name"]: x for x in genes}
    for c in [c for c in controls.split(",") if c]:
        e, _, label = c.partition(":")
        tasks += [dict(name=field_name(label or e, 0.0, d), gene=label or e, r=0.0, diet=d, rxns=by_n[e]["rxns"])
                  for d in diets]
    tasks = [t for t in tasks if not (OUT / SUB / f"{t['name']}.npz").exists()]
    log(f"{len(tasks)} QPs, {workers} processes, no new start after {deadline_min:.0f} min")
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn"), initializer=_init) as pool:
        futs = {}
        for k, t in enumerate(tasks):
            t["limit"] = 60 * 30.0
            futs[pool.submit(_solve_gated, t, t0, deadline_min)] = t["name"]
        for f in as_completed(futs):
            r = f.result()
            with open(OUT / ("solve.jsonl" if SUB == "fields" else f"solve_{SUB}.jsonl"), "a") as fh:
                fh.write(json.dumps(r, default=float) + "\n")
            log(f"  {r['name']:16s} {r['status']:10s} {r.get('seconds', 0):7.1f}s  ‖Δ‖ {r.get('l2', float('nan')):.4f}"
                f"  responders {r.get('n_resp', '-')}  viol {r.get('violation')}")
    (OUT / ("solve.done" if SUB == "fields" else f"solve_{SUB}.done")).write_text(f"{time.time() - t0:.0f}")
    log(f"solver lane done in {(time.time() - t0) / 60:.1f} min")


def _solve_gated(task: dict, t0: float, deadline_min: float) -> dict:
    if time.time() - t0 > deadline_min * 60:
        return dict(name=task["name"], status="skipped", seconds=0.0)
    return _solve(task)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "prep":
        prep()
    elif cmd == "solve":
        kw = dict(a.split("=", 1) for a in sys.argv[2:])
        solve(int(kw.get("workers", 6)), float(kw.get("deadline", 27)), kw.get("controls", ""))
    elif cmd == "train":
        from pah_fields_train import train
        train(**{k: float(v) for k, v in (a.split("=", 1) for a in sys.argv[2:])})
    elif cmd == "unseen":
        from pah_fields_train import unseen
        unseen()
    elif cmd == "analyse":
        from pah_fields_train import analyse
        analyse()
    else:
        raise SystemExit(__doc__)
