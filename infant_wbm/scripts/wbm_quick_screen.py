"""Quick whole-body screen (a first look, not a study): exact two-arm marker values for a few genes on the female
day-1 infant whole-body model, with the free exact shortcut and a wall-clock cap.

    uv run --no-sync python scripts/wbm_quick_screen.py --panel PANEL.json --out DIR [--workers 6] [--cap-min 40]

One LP carries every marker demand column and one sum column per gene (D_g = sum of the gene's reactions), so a single
payload serves every task:

    W(m)     max DM_m, nothing forced                       wild-type maximum and its flux vector
    Z(g)     max D_g                                        z
    H(g, m)  D_g >= fix(0.75 z 1e6) / 1e6, max DM_m         healthy arm, as checkIEM_WBM
    K(g, m)  the gene's reactions closed, max DM_m          disease arm

Shortcut (exact): if the W(m) optimum carries no flux through the gene's reactions, it stays feasible and optimal when
they are closed, so K(g, m) = W(m). If it already carries D_g >= the healthy bound, H(g, m) = W(m).
Results are appended to wbm_labels.jsonl as they finish; a rerun skips what is already there.
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.analysis import iem  # noqa: E402
from pku_wbm.build.day_model import infant_wbm  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.lp.container import from_model  # noqa: E402
from pku_wbm.lp.solvers import session  # noqa: E402
from pku_wbm.matlab_compat import fix  # noqa: E402
from pku_wbm.paths import raw_dir  # noqa: E402

PAPER = raw_dir() / "infant-WBM-paper"
TOL0 = 1e-9
DM_OPEN = 1e5
_W: dict = {}


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def _init(payload: bytes) -> None:
    _W["lp"] = pickle.loads(payload)


def _solve(task: dict) -> dict:
    """One cold LP on a copy of the problem: bound edits, then maximise column j."""
    lp = _W["lp"].copy()
    for cols, lo, hi in task["bounds"]:
        cols = np.atleast_1d(np.asarray(cols, int))
        if lo is not None:
            lp.col_lb[cols] = lo
        if hi is not None:
            lp.col_ub[cols] = hi
    lp.obj[:] = 0.0
    lp.obj[task["j"]] = 1.0
    lp.maximize = True
    t = time.time()
    sol = session(lp, "highs", **task["opts"]).solve()
    out = dict(key=task["key"], status=sol.status, value=float(sol.x[task["j"]]) if sol.ok else None,
               seconds=round(time.time() - t, 1))
    if task.get("want_x") and sol.ok:
        out["x"] = np.asarray(sol.x, float)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--cap-min", type=float, default=40.0, help="wall-clock cap of this launch")
    ap.add_argument("--lp-limit", type=float, default=300.0, help="time limit of one LP, seconds")
    ap.add_argument("--extra-margin-min", type=float, default=8.0, help="start the extra markers only with this left")
    ap.add_argument("--only-w", default=None, help="solve only these wild-type LPs (comma-separated markers) and stop")
    ap.add_argument("--only-arms", default=None, help="solve only the two arms of these markers, from a seeded folder")
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.cap_min * 60
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    panel = json.loads(Path(args.panel).read_text())
    genes, core, extra = panel["genes"], panel["markers"], panel["extra_markers"]
    allm = core + extra

    model = infant_wbm(load_mat_model(PAPER / "models" / "babyGirl.mat"), "female", 1)
    model.id = "female_day_1_built"
    model, _ = iem.timepoint_setup(model, "female", 1, solver="highs", tyr_lb=-1.5, growth="skip")
    gr = model.str_field("grRules")
    for g in genes:  # the panel's indices were read from the stored day-1 model: they must be the built model's
        if iem.get_rxns_from_gene(gr, f"{g['entrez']}.1", 1) != g["wb_rxns"]:
            raise SystemExit(f"{g['name']}: reaction indices differ between the stored and the built model")

    lp = from_model(model, coupling="rows")
    lp.obj[:] = 0.0
    row_of = {x: i for i, x in enumerate(model.mets)}
    n_dm = len(allm)
    dm = sp.csr_matrix((-np.ones(n_dm), ([row_of[x] for x in allm], np.arange(n_dm))), shape=(lp.n_rows, n_dm))
    dm_cols = [int(j) for j in lp.add_cols(dm, 0.0, 1000.0, 0.0, [f"DM_{x}" for x in allm])]
    dcol: dict[str, int] = {}
    for g in genes:
        j = int(lp.add_cols(None, -1e5, 1e5, 0.0, [f"__D_{g['entrez']}__"], k=1)[0])
        rx = np.asarray(g["wb_rxns"], int)
        row = sp.csr_matrix((np.r_[np.ones(len(rx)), -1.0], (np.zeros(len(rx) + 1, int), np.r_[rx, j])),
                            shape=(1, lp.n_cols))
        lp.add_rows(row, 0.0, 0.0, [f"__sum_{g['entrez']}__"])
        lp.col_lb[j], lp.col_ub[j] = -np.inf, np.inf
        dcol[g["entrez"]] = j
    log(f"model {model.id}: LP {lp.n_rows} x {lp.n_cols}; {len(genes)} genes, {len(core)} core + {len(extra)} extra "
        f"markers; setup {time.time() - t0:.0f}s")

    labels = out / "wbm_labels.jsonl"
    done: dict[tuple, dict] = {}
    if labels.exists():
        for line in labels.read_text().splitlines():
            r = json.loads(line)
            done[tuple(r["key"])] = r
    xpath = out / "wt_flux.npz"
    flux: dict[str, np.ndarray] = {}
    if xpath.exists():
        with np.load(xpath) as f:
            flux = {k: f[k] for k in f.files}
    fh = open(labels, "a")

    def record(r: dict) -> None:
        x = r.pop("x", None)
        if x is not None:
            flux[r["key"][1]] = x
            np.savez(xpath, **flux)
        done[tuple(r["key"])] = r
        fh.write(json.dumps(r) + "\n")
        fh.flush()
        log(f"  {'/'.join(r['key']):28s} {r['status']:10s} {r['value']!s:>22} {r['seconds']:6.1f}s"
            + (" shortcut" if r.get("shortcut") else ""))

    opts = dict(time_limit=args.lp_limit, method="simplex", inf_bound=1e6, threads=1)
    pool = ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn"), initializer=_init,
                               initargs=(pickle.dumps(lp),))

    def run(tasks: list[dict]) -> bool:
        """Solve in submission order; False when the cap stopped it."""
        tasks = [t for t in tasks if tuple(t["key"]) not in done]
        futs = {pool.submit(_solve, t): t for t in tasks}
        pending = set(futs)
        while pending:
            if time.time() > deadline:
                for f in pending:
                    f.cancel()
                log(f"cap reached: {len(pending)} LPs left unsolved")
                return False
            fin, pending = wait(pending, timeout=5, return_when=FIRST_COMPLETED)
            for f in fin:
                try:
                    record(f.result())
                except Exception as e:  # noqa: BLE001
                    log(f"  task failed {futs[f]['key']}: {e!r}")
        return True

    def w_tasks(names: list[str]) -> list[dict]:
        return [dict(key=["W", x], j=dm_cols[allm.index(x)], bounds=[([dm_cols[allm.index(x)]], None, DM_OPEN)],
                     opts=opts, want_x=True) for x in names if x not in flux]

    def arm_tasks(names: list[str], n_check: int = 0) -> list[dict]:
        tasks, checks = [], []
        for g in genes:
            e = g["entrez"]
            zr = done.get(("Z", e))
            if not zr or zr["status"] != "optimal" or abs(zr["value"]) <= 1e-6:
                log(f"  {g['name']}: no usable z ({zr['status'] if zr else 'missing'}), gene left out")
                continue
            lb_d = float(fix(0.75 * zr["value"] * 1e6) / 1e6)
            rx = np.asarray(g["wb_rxns"], int)
            for x in names:
                wr = done.get(("W", x))
                if not wr or wr["status"] != "optimal" or x not in flux:
                    continue
                j, xs, w = dm_cols[allm.index(x)], flux[x], wr["value"]
                opened = ([j], None, DM_OPEN)
                if ("H", e, x) not in done:
                    if xs[dcol[e]] >= lb_d - TOL0:
                        record(dict(key=["H", e, x], status="optimal", value=w, seconds=0.0, shortcut=True))
                    else:
                        tasks.append(dict(key=["H", e, x], j=j, bounds=[([dcol[e]], lb_d, None), opened], opts=opts))
                closed = [(rx.tolist(), 0.0, 0.0), ([dcol[e]], 0.0, None), opened]
                if ("K", e, x) not in done:
                    if float(np.abs(xs[rx]).max()) <= TOL0:
                        record(dict(key=["K", e, x], status="optimal", value=w, seconds=0.0, shortcut=True))
                        if len(checks) < n_check and ("Kcheck", e, x) not in done:
                            checks.append(dict(key=["Kcheck", e, x], j=j, bounds=closed, opts=opts))
                    else:
                        tasks.append(dict(key=["K", e, x], j=j, bounds=closed, opts=opts))
        cut = sum(1 for t in tasks if t["key"][1] == genes[0]["entrez"])
        return tasks[:cut] + checks + tasks[cut:]  # the shortcut checks run right after the first gene

    phases = []
    if args.only_w:  # side lane: a few wild-type LPs with their own time limit, into their own folder
        ok = run(w_tasks(args.only_w.split(",")))
        for p in list(getattr(pool, "_processes", {}).values()):
            p.terminate()
        pool.shutdown(wait=False, cancel_futures=True)
        log(f"side lane done in {(time.time() - t0) / 60:.1f} min (complete: {ok})")
        return 0
    if args.only_arms:  # side lane: the arms of markers whose W and flux vector are already in this folder
        tasks = arm_tasks(args.only_arms.split(","))
        log(f"arms lane: {len(tasks)} LPs to solve")
        ok = run(tasks)
        for p in list(getattr(pool, "_processes", {}).values()):
            p.terminate()
        pool.shutdown(wait=False, cancel_futures=True)
        log(f"arms lane done in {(time.time() - t0) / 60:.1f} min (complete: {ok})")
        return 0
    ok = run(w_tasks(core) + [dict(key=["Z", g["entrez"]], j=dcol[g["entrez"]], bounds=[], opts=opts) for g in genes])
    phases.append(("A", ok, round(time.time() - t0)))
    z_pah = done.get(("Z", "5053"), {}).get("value")
    if z_pah is not None:
        log(f"gate: PAH z = {z_pah:.6f} (earlier run 8.936010): {'ok' if abs(z_pah - 8.9360095) < 1e-3 else 'DEVIATES'}")
    if ok:
        tasks = arm_tasks(core, n_check=3)
        log(f"phase B: {len(tasks)} LPs to solve")
        ok = run(tasks)
        phases.append(("B", ok, round(time.time() - t0)))
    if ok and extra and deadline - time.time() > args.extra_margin_min * 60:
        ok = run(w_tasks(extra))
        if ok:
            tasks = arm_tasks(extra)
            log(f"phase C (extra markers): {len(tasks)} LPs to solve")
            ok = run(tasks)
        phases.append(("C", ok, round(time.time() - t0)))
    for p in list(getattr(pool, "_processes", {}).values()):
        p.terminate()
    pool.shutdown(wait=False, cancel_futures=True)
    fh.close()
    (out / "screen_meta.json").write_text(json.dumps(dict(
        model=model.id, lp=[lp.n_rows, lp.n_cols], n_model_cols=int(model.n_rxns), markers=allm, core=core,
        dm_cols=dm_cols, dcol=dcol, opts=opts, workers=args.workers, phases=phases,
        seconds=round(time.time() - t0, 1)), indent=1))
    log(f"done in {(time.time() - t0) / 60:.1f} min; phases {phases}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
