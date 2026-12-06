"""Data stages of the graph-learning programme (exact LP labels), runnable from either environment.

    python -m pku_wbm.screen.stages network  --config CFG --run RUN --kind redhuman
    python -m pku_wbm.screen.stages pilot    --config CFG --run RUN
    python -m pku_wbm.screen.stages atlas    --config CFG --run RUN --kind redhuman

Every stage writes into the run directory, logs to RUN/logs/<stage>.log and leaves RUN/<stage>.DONE when complete.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from ..paths import PROJECT_ROOT, raw_dir
from . import protocol as P
from . import table as T

REPO_ROOT = PROJECT_ROOT.parent


def load_cfg(path: str | Path) -> dict[str, Any]:
    return yaml.safe_load(Path(path).read_text())


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Run:
    """The run directory: config copy, manifest, logs, DONE markers."""

    def __init__(self, root: str | Path, cfg_path: str | Path):
        self.root = Path(root)
        (self.root / "logs").mkdir(parents=True, exist_ok=True)
        self.cfg_path = Path(cfg_path)
        cfg_copy = self.root / "config.yaml"
        if not cfg_copy.exists():
            shutil.copy(self.cfg_path, cfg_copy)
        self.cfg = load_cfg(cfg_copy)
        man = self.root / "manifest.json"
        self.manifest = json.loads(man.read_text()) if man.exists() else {
            "created": time.strftime("%Y-%m-%d %H:%M:%S"), "config_sha256": sha256(cfg_copy),
            "host": platform.node(), "python": sys.version.split()[0], "stages": {}}
        if sha256(self.cfg_path) != self.manifest["config_sha256"]:
            self.deviation(f"source config {self.cfg_path} differs from the run's copy; the run keeps its copy")
        self.save()

    def path(self, *parts: str) -> Path:
        p = self.root.joinpath(*parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def log(self, stage: str, msg: str) -> None:
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(self.root / "logs" / f"{stage}.log", "a") as fh:
            fh.write(line + "\n")

    def deviation(self, msg: str) -> None:
        with open(self.root / "DEVIATIONS.md", "a") as fh:
            fh.write(f"- {time.strftime('%Y-%m-%d %H:%M:%S')}: {msg}\n")

    def done(self, stage: str) -> bool:
        return (self.root / f"{stage}.DONE").exists()

    def finish(self, stage: str, info: dict[str, Any]) -> None:
        self.manifest["stages"][stage] = {"finished": time.strftime("%Y-%m-%d %H:%M:%S"), **info}
        self.save()
        (self.root / f"{stage}.DONE").write_text(json.dumps(info, default=str))

    def save(self) -> None:
        (self.root / "manifest.json").write_text(json.dumps(self.manifest, indent=1, default=str))


def net_path(cfg: dict[str, Any], kind: str) -> Path:
    p = cfg["networks"][kind]["path"]
    return REPO_ROOT / p if kind == "redhuman" else raw_dir() / p


def setup_network(cfg: dict[str, Any], kind: str):
    net = P.load_network(kind, net_path(cfg, kind))
    pr = cfg["protocol"]
    lb, ub = P.cap_free_bounds(net, pr["nutrient_cap"])
    lb, ub, f = P.with_growth_floor(net, lb, ub, pr["growth_floor"])
    return net, lb, ub, f


# ---------------------------------------------------------------- stage: network

def stage_network(run: Run, kind: str) -> None:
    cfg, st = run.cfg, f"network_{kind}"
    nproc = cfg["labels"]["nproc"]
    t0 = time.time()
    net, lb, ub, f = setup_network(cfg, kind)
    run.log(st, f"{kind}: {net.n_mets} x {net.n_rxns}, nnz {net.S.nnz}, boundary {len(net.ex)}, growth max {f:.6f}")
    sets = P.essential_sets(net.rules)
    run.log(st, f"genes with a needed reaction: {len(sets)}")
    if kind == "redhuman":
        from ..analysis import iem
        diff = [g for g, R in sets.items() if sorted(iem.get_rxns_from_gene(net.rules, f"{g}.1", causal=1)) != R]
        run.log(st, f"cross-check against get_rxns_from_gene: {len(diff)} genes differ (COBRA parenthesis quirk), e.g. {diff[:5]}")
    caps = P.gene_capacities(net, lb, ub, sets, nproc)
    defects, why = P.eligible_defects(sets, caps, cfg["protocol"]["zmin"])
    reasons: dict[str, int] = {}
    for r in why.values():
        reasons[r] = reasons.get(r, 0) + 1
    n_gene = sum(len(d.genes) for d in defects)
    run.log(st, f"eligible: {n_gene} genes -> {len(defects)} unique reaction sets; excluded {reasons}")
    wt = P.wild_type_maxima(net, lb, ub, net.ex, nproc)
    universe = P.marker_universe(net, wt["W"], wt["reactions"], cfg["protocol"]["marker_wmin"])
    unb = [net.ex_met[net.ex_pos[int(j)]] for j, w in zip(wt["reactions"], wt["W"]) if np.isinf(w)]
    if kind == "humangem":
        names = {}
        for k, j in enumerate(net.ex):
            m = net.ex_met[k]
            names.setdefault(net.met_names[net.met_index[m]].lower(), m)
        focus = [names[x.lower()] for x in cfg["markers"]["focus_humangem"] if x.lower() in names]
        n_panel = cfg["splits"]["humangem"]["n_markers"]
    else:
        focus = cfg["markers"]["focus_redhuman"]
        n_panel = cfg["markers"]["n_panel"]
    markers, missing = P.choose_markers(net, universe, focus, n_panel, cfg["seed"])
    run.log(st, f"marker universe {len(universe)}; unbounded secretion {unb}; panel {len(markers)}; focus missing {missing}")
    W = dict(zip(wt["reactions"].tolist(), wt["W"].tolist()))
    out = {
        "kind": kind, "growth_max": f, "n_mets": net.n_mets, "n_rxns": net.n_rxns, "nnz": int(net.S.nnz),
        "genes_with_needed_reaction": len(sets), "excluded": why,
        "defects": [{"id": d.id, "rxns": list(d.rxns), "genes": d.genes, "z": d.z, "s": d.s,
                     "rxn_ids": [net.rxns[r] for r in d.rxns],
                     "subsystems": sorted({net.subsystems[r] for r in d.rxns})} for d in defects],
        "markers": [int(j) for j in markers], "marker_mets": [net.ex_met[net.ex_pos[int(j)]] for j in markers],
        "W_markers": [W[int(j)] for j in markers], "focus_missing": missing,
        "universe": [int(j) for j in universe], "unbounded_secretion": unb,
        "W_boundary": {net.rxns[int(j)]: (None if not np.isfinite(w) else w) for j, w in W.items()},
        "capacities": {g: list(v) for g, v in caps.items()},
    }
    T.save_json(run.path(f"{st}.json"), out)
    run.finish(st, {"defects": len(defects), "markers": len(markers), "growth_max": f, "seconds": time.time() - t0})


def load_network_stage(run: Run, kind: str) -> dict[str, Any]:
    return json.loads(run.path(f"network_{kind}.json").read_text())


def defects_from(info: dict[str, Any]) -> list[P.Defect]:
    return [P.Defect(id=d["id"], rxns=tuple(d["rxns"]), genes=d["genes"], z=d["z"], s=d["s"]) for d in info["defects"]]


# ---------------------------------------------------------------- stage: pilot (gate G1)

def stage_pilot(run: Run) -> dict[str, Any]:
    cfg, st = run.cfg, "pilot"
    info = load_network_stage(run, "redhuman")
    net, lb, ub, f = setup_network(cfg, "redhuman")
    defects = defects_from(info)
    named = cfg["exam"]["named_genes"]
    pick = {name: next(i for i, d in enumerate(defects) if g in d.genes) for name, g in named.items()}
    sel = [defects[i] for i in pick.values()]
    markers = info["markers"]
    conds = T.atlas_conditions(sel, cfg["protocol"]["min_frac"])
    nproc = cfg["labels"]["nproc"]
    t0 = time.time()
    res = T.run_conditions(net, lb, ub, conds, markers, run.path("pilot_shards"), task_size=1, nproc=nproc,
                           log=run.root / "logs" / "pilot.log")
    wall = time.time() - t0
    A = T.atlas_arrays(res, len(sel))
    W = np.array(info["W_markers"])
    h, d = A["H"] / W, A["D"] / W
    mm = info["marker_mets"]
    col = {m: a for a, m in enumerate(mm)}
    mk = cfg["markers"]
    row = {name: k for k, name in enumerate(pick)}
    fam = [col[m] for m in mk["pku_family"] if m in col]
    checks = {
        "growth": abs(f - 73.3213) <= 1e-4,
        "z_PAH": abs(sel[row["PAH"]].z - 45.488) <= 1e-3,
        "z_GCH1": abs(sel[row["GCH1"]].z - 226.041) <= 1e-3,
        "n_defects": abs(len(defects) - 530) <= 5,
        "PAH_family": int(np.sum((h[row["PAH"], fam] <= 0.35) & (d[row["PAH"], fam] >= 0.95))) >= min(5, len(fam)),
        "PAH_tyr": bool(d[row["PAH"], col[mk["tyr"]]] <= 0.6),
        "QDPR_bh2": bool(h[row["QDPR"], col[mk["bh2"]]] <= 0.4),
        "GCH1_bh4": bool(d[row["GCH1"], col[mk["bh4"]]] <= 0.05),
        "invariants": bool(np.nanmax(np.r_[h.ravel(), d.ravel()]) <= 1 + 1e-6),
    }
    # throughput: LP seconds per solved value and certificate rate, projected to the full atlas on nproc processes
    solved = int(np.isin(res["prov"], [T.SOLVED, T.COLD]).sum())
    cert_rate_D = float((A["prov_D"] == T.CERTIFIED).mean())
    cert_rate_H = float((A["prov_H"] == T.CERTIFIED).mean())
    per_lp = res["lp_seconds"] / max(res["n_solves"], 1)
    n_def, n_mark = len(defects), len(markers)
    task = cfg["labels"]["task_size"]
    lps = n_def * n_mark * ((1 - cert_rate_H) + (1 - cert_rate_D)) + (n_def / task) * n_mark
    eff = min(nproc, 10)
    projected = lps * per_lp / eff / 60
    out = {"checks": checks, "passed": all(checks.values()), "wall_s": wall, "per_lp_s": per_lp,
           "cert_rate_H": cert_rate_H, "cert_rate_D": cert_rate_D, "solved": solved,
           "projected_atlas_min": projected,
           "signatures": {name: {"h": dict(zip(mm, h[k].round(4).tolist())), "d": dict(zip(mm, d[k].round(4).tolist()))}
                          for name, k in row.items()}}
    T.save_json(run.path("pilot.json"), out)
    run.log(st, f"G1 checks: {checks}")
    run.log(st, f"per LP {1e3*per_lp:.0f} ms; certificates H {cert_rate_H:.2f}, D {cert_rate_D:.2f}; projected atlas "
                f"{projected:.1f} min for {n_def} x {n_mark} on {nproc} processes")
    run.finish(st, {"passed": out["passed"], "projected_atlas_min": projected})
    return out


# ---------------------------------------------------------------- stage: atlas (L1, L3)

def stage_atlas(run: Run, kind: str, max_defects: int | None = None, priority: list[str] | None = None) -> None:
    cfg, st = run.cfg, f"atlas_{kind}"
    info = load_network_stage(run, kind)
    net, lb, ub, f = setup_network(cfg, kind)
    defects = defects_from(info)
    markers = info["markers"]
    if kind == "redhuman":
        pil = json.loads(run.path("pilot.json").read_text())
        if pil["projected_atlas_min"] > cfg["markers"]["table_cap_projected_min"]:
            n = cfg["markers"]["n_panel_fallback"]
            markers = markers[:n]
            run.deviation(f"atlas panel reduced to {n} markers (pilot projected {pil['projected_atlas_min']:.1f} min)")
    # priority: exam-block defects first (so a time cap keeps them), then a seeded order
    rng = np.random.default_rng(cfg["seed"])
    exam_subs = set(cfg["exam"]["subsystems"])
    first = [i for i, d in enumerate(info["defects"]) if exam_subs & set(d["subsystems"])]
    rest = [i for i in rng.permutation(len(defects)).tolist() if i not in set(first)]
    order_def = first + rest
    if max_defects is not None:
        named = set((cfg["exam"]["named_genes_humangem"] if kind == "humangem" else cfg["exam"]["named_genes"]).values())
        keep = [i for i in order_def if named & set(defects[i].genes)]
        keep += [i for i in order_def if i not in set(keep)][: max(0, max_defects - len(keep))]
        order_def = keep
    conds = T.atlas_conditions(defects, cfg["protocol"]["min_frac"])
    order = [c for i in order_def for c in (2 * i, 2 * i + 1)]
    lab = cfg["labels"]
    res = T.run_conditions(net, lb, ub, conds, markers, run.path(f"{st}_shards"), task_size=2 * lab["task_size"],
                           nproc=lab["nproc"], time_cap=lab["table_time_cap_min"] * 60,
                           log=run.root / "logs" / f"{st}.log", order=order)
    A = T.atlas_arrays(res, len(defects))
    W = np.array(info["W_markers"])[: len(markers)]
    np.savez(run.path(f"{st}.npz"), H=A["H"], D=A["D"], prov_H=A["prov_H"], prov_D=A["prov_D"], done=A["done"],
             W=W, markers=np.array(markers), defect_index=np.arange(len(defects)))
    n_done = int(A["done"].sum())
    run.log(st, f"atlas: {n_done}/{len(defects)} defects complete; {res['n_solves']} LPs, {res['lp_seconds']/60:.1f} "
                f"CPU-min in LPs; provenance counts {np.bincount(np.r_[A['prov_H'].ravel(), A['prov_D'].ravel()], minlength=7).tolist()}")
    run.finish(st, {"defects_done": n_done, "markers": len(markers), "n_solves": res["n_solves"],
                    "lp_cpu_min": res["lp_seconds"] / 60})


# ---------------------------------------------------------------- stage: splits

def atlas_normalised(run: Run, kind: str) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
    from .splits import normalise
    info = load_network_stage(run, kind)
    a = np.load(run.path(f"atlas_{kind}.npz"))
    H, D, W = a["H"], a["D"], a["W"]
    done = a["done"]
    H = np.where(done[:, None], H, np.nan)
    D = np.where(done[:, None], D, np.nan)
    h, d, clipped = normalise(H, D, W)
    return info, h, d, a["markers"]


def stage_splits(run: Run) -> None:
    from .splits import humangem_splits, make_splits
    cfg, st = run.cfg, "splits"
    info, h, d, markers = atlas_normalised(run, "redhuman")
    net = P.load_network("redhuman", net_path(cfg, "redhuman"))
    sp_ = make_splits(info["defects"], net.subsystems, h, d, cfg, cfg["exam"]["named_genes"])
    sizes = {k: len(v) for k, v in sp_["sets"].items()}
    run.log(st, f"sets {sizes}; test C subsystems {sp_['test_c_subsystems']}; quarantine {sp_['quarantine_why']}")
    run.log(st, f"standard exam holds out {len(sp_['standard_exam']['exam'])}, trains on {len(sp_['standard_exam']['train'])}")
    out = {"redhuman": sp_}
    if run.done("atlas_humangem"):
        hinfo, hh, hd, _ = atlas_normalised(run, "humangem")
        out["humangem"] = humangem_splits(hinfo["defects"], hh, hd, cfg, cfg["exam"]["named_genes_humangem"])
        run.log(st, f"humangem: exam {len(out['humangem']['exam'])}, test {len(out['humangem']['test'])}, pool {len(out['humangem']['pool_order'])}")
    T.save_json(run.path("splits.json"), out)
    run.finish(st, {"sizes": sizes, "humangem": "humangem" in out})


# ---------------------------------------------------------------- stage: QA (gate G2)

def stage_qa(run: Run, kind: str = "redhuman") -> dict[str, Any]:
    from . import qa
    cfg, st = run.cfg, f"qa_{kind}"
    info = load_network_stage(run, kind)
    net, lb, ub, f = setup_network(cfg, kind)
    defects = defects_from(info)
    a = np.load(run.path(f"atlas_{kind}.npz"))
    done = np.flatnonzero(a["done"])
    conds_all = T.atlas_conditions(defects, cfg["protocol"]["min_frac"])
    rows = np.ravel(np.c_[2 * done, 2 * done + 1])
    conds = [conds_all[i] for i in rows]
    vals = np.empty((len(rows), len(a["markers"])))
    prov = np.empty_like(vals, dtype=np.int8)
    vals[0::2], vals[1::2] = a["H"][done], a["D"][done]
    prov[0::2], prov[1::2] = a["prov_H"][done], a["prov_D"][done]
    n_cold = max(200, int(0.01 * vals.size))
    rep = qa.check(net, lb, ub, conds, a["markers"], vals, prov, a["W"], cfg["seed"], n_cold=n_cold,
                   nproc=cfg["labels"]["nproc"])
    T.save_json(run.path(f"{st}.json"), rep)
    run.log(st, f"G2 {kind}: {rep}")
    run.finish(st, {"passed": rep["passed"]})
    return rep


# ---------------------------------------------------------------- stage: L2 mid-training perturbations

def stage_l2(run: Run) -> None:
    from . import perturb
    cfg, st = run.cfg, "l2"
    info = load_network_stage(run, "redhuman")
    split = json.loads(run.path("splits.json").read_text())["redhuman"]
    net, lb, ub, f = setup_network(cfg, "redhuman")
    markers = info["markers"]
    nproc = cfg["labels"]["nproc"]
    # active reactions: carry flux in some wild-type marker optimum
    wt = P.wild_type_maxima(net, lb, ub, markers, nproc, keep_solutions=True)
    active = np.zeros(net.n_rxns, bool)
    for v in wt["solutions"].values():
        active |= np.abs(v) > 1e-9
    np.savez(run.path("wt_solutions.npz"), markers=np.array(markers),
             V=np.stack([wt["solutions"][int(j)] for j in markers]).astype(np.float32))
    excl = np.zeros(net.n_rxns, bool)
    for k in ("val", "test_b", "test_c", "exam", "quarantine", "unlabelled"):
        for i in split["sets"][k]:
            excl[info["defects"][i]["rxns"]] = True
    exam_subs = set(cfg["exam"]["subsystems"])
    excl |= np.array([s in exam_subs for s in net.subsystems])
    excl[net.ex] = True
    excl[net.biomass] = True
    allowed = active & ~excl
    cur = perturb.currency_metabolites(net.S)
    adj = perturb.reaction_adjacency(net.S, cur)
    l2 = cfg["labels"]["l2"]
    sets = perturb.sample_sets(adj, allowed, l2["n_perturbations"], tuple(l2["set_size"]), cfg["seed"] + 2)
    run.log(st, f"allowed reactions {int(allowed.sum())} (active {int(active.sum())}, excluded {int(excl.sum())}); sampled {len(sets)} sets")
    rng = np.random.default_rng(cfg["seed"] + 3)
    forced = rng.random(len(sets)) < l2["frac_forced"]
    caps = P.gene_capacities(net, lb, ub, {str(i): list(R) for i, R in enumerate(sets) if forced[i]}, nproc)
    conds, meta = [], []
    for i, R in enumerate(sets):
        mk = tuple(int(x) for x in rng.choice(markers, size=l2["markers_per_perturbation"], replace=False)) + (net.biomass,)
        if forced[i]:
            zp, zm, _ = caps[str(i)]
            if not (np.isfinite(zp) and np.isfinite(zm)) or max(zp, zm) <= cfg["protocol"]["zmin"]:
                forced[i] = False
            else:
                s = 1.0 if zp >= zm else -1.0
                z = max(zp, zm)
                conds.append(T.Condition(forced=R, s=s, rhs=cfg["protocol"]["min_frac"] * z, markers=mk))
                meta.append({"rxns": list(R), "type": "forced", "s": s, "z": z, "markers": list(mk)})
                continue
        conds.append(T.Condition(closed=R, markers=mk))
        meta.append({"rxns": list(R), "type": "closed", "s": 1.0, "z": None, "markers": list(mk)})
    allm = sorted(set(markers) | {net.biomass})
    res = T.run_conditions(net, lb, ub, conds, allm, run.path("l2_shards"), task_size=16, nproc=nproc,
                           log=run.root / "logs" / "l2.log")
    W = dict(zip(info["markers"], info["W_markers"]))
    W[net.biomass] = f
    np.savez(run.path("l2.npz"), values=res["values"], prov=res["prov"], markers=np.array(allm),
             W=np.array([W[j] for j in allm]))
    T.save_json(run.path("l2.json"), {"perturbations": meta, "allowed": int(allowed.sum())})
    n_inf = int((res["prov"] == T.INFEASIBLE).any(axis=1).sum())
    run.log(st, f"L2: {len(conds)} perturbations ({int(forced.sum())} forced), {res['n_solves']} LPs, "
                f"{res['lp_seconds']/60:.1f} CPU-min; {n_inf} with an infeasible value (dropped in training)")
    run.finish(st, {"perturbations": len(conds), "n_solves": res["n_solves"]})


# ---------------------------------------------------------------- stage: L6 probe targets

def _l6_worker(idx: list[int]) -> list[tuple[float, float, float]]:
    net, lb, ub = P._CTX["net"], P._CTX["lb"], P._CTX["ub"]
    s = P.Session(net.S, lb, ub)
    out = []
    for r in idx:
        s.set_cost(r, 1.0)
        _, vmax = s.solve()
        s.set_cost(r, -1.0)
        _, vmin = s.solve()
        s.set_cost(r, 0.0)
        out.append((vmax, -vmin if np.isfinite(vmin) else -np.inf))
    s.set_cost(net.biomass, 1.0)
    res = []
    for (vmax, vmin), r in zip(out, idx):
        if r == net.biomass or P.closure_conflict(lb, ub, [r]):
            res.append((vmin, vmax, np.nan))
            continue
        s.set_bounds(r, 0.0, 0.0)
        _, g = s.solve()
        s.restore([r])
        res.append((vmin, vmax, g))
    return res


def stage_l6(run: Run) -> None:
    cfg, st = run.cfg, "l6"
    net, lb, ub, f = setup_network(cfg, "redhuman")
    lb0 = lb.copy()
    lb0[net.biomass] = 0.0                    # flux ranges and knockout growth without the growth floor
    nproc = cfg["labels"]["nproc"]
    idx = list(range(net.n_rxns))
    parts = [idx[i::nproc] for i in range(nproc)]
    res = P.pmap(_l6_worker, parts, nproc, dict(net=net, lb=lb0, ub=ub))
    vmin, vmax, ko = (np.full(net.n_rxns, np.nan) for _ in range(3))
    for p, r in zip(parts, res):
        for j, (a, b, c) in zip(p, r):
            vmin[j], vmax[j], ko[j] = a, b, c
    blocked = (np.abs(vmin) <= 1e-9) & (np.abs(vmax) <= 1e-9)
    np.savez(run.path("l6.npz"), fva_min=vmin, fva_max=vmax, ko_growth=ko / f, blocked=blocked, growth_max=f)
    run.log(st, f"L6: blocked {int(blocked.sum())}, unbounded range {int((~np.isfinite(vmax) | ~np.isfinite(vmin)).sum())}, "
                f"growth-essential {int((ko / f < 1e-6).sum())}")
    run.finish(st, {"blocked": int(blocked.sum())})


# ---------------------------------------------------------------- stage: L4 explanation ground truth

def stage_l4(run: Run, extra: dict[str, list[int]] | None = None, tag: str = "l4") -> None:
    from . import perturb
    from .splits import decompose
    cfg, st = run.cfg, tag
    info, h, d, markers = atlas_normalised(run, "redhuman")
    split = json.loads(run.path("splits.json").read_text())["redhuman"]
    net, lb, ub, f = setup_network(cfg, "redhuman")
    defects = defects_from(info)
    mets = [net.ex_met[net.ex_pos[int(j)]] for j in markers]
    col = {m: a for a, m in enumerate(mets)}
    s = d - h
    _, _, E = decompose(s, split["sets"]["train"])
    named = split["named"]
    mk = cfg["markers"]
    pairs = [(named["PAH"], col[m]) for m in ["phe_L_e", "phpyr_e", "2hyoxplac_e", "pheacgln_e", mk["tyr"], mk["hpp"]] if m in col]
    pairs += [(named["QDPR"], col[mk["bh2"]]), (named["QDPR"], col["phe_L_e"]), (named["GCH1"], col[mk["bh4"]]),
              (named["PCBD1"], col[mk["qbh2"]])]
    rng = np.random.default_rng(cfg["seed"] + 4)
    tb = [i for i in rng.permutation(split["sets"]["test_b"]).tolist() if np.nanmax(np.abs(E[i])) >= 0.1]
    for i in tb:
        if len(pairs) >= cfg["labels"]["l4"]["n_pairs"]:
            break
        pairs.append((int(i), int(np.nanargmax(np.abs(E[i])))))
    cur = perturb.currency_metabolites(net.S)
    adj = perturb.reaction_adjacency(net.S, cur)
    l4 = cfg["labels"]["l4"]
    conds, meta = [], []
    for p, (i, a) in enumerate(pairs):
        dfx = defects[i]
        j = int(markers[a])
        excl = set(dfx.rxns) | {j, net.biomass}
        if extra is None:
            near = perturb.near_candidates(adj, dfx.rxns, j, excl, l4["near_candidates"], l4["near_steps"], rng)
            pool = [r for r in range(net.n_rxns) if r not in excl and r not in set(near)]
            rand = rng.choice(pool, size=l4["random_candidates"], replace=False).tolist()
            cands = [(r, "near") for r in near] + [(int(r), "random") for r in rand]
        else:
            cands = [(int(r), "attribution") for r in extra.get(str(p), []) if r not in excl]
        for r, kind in cands:
            conds.append(T.Condition(forced=dfx.rxns, s=dfx.s, rhs=cfg["protocol"]["min_frac"] * dfx.z, closed=(r,), markers=(j,)))
            conds.append(T.Condition(closed=tuple(dfx.rxns) + (r,), markers=(j,)))
            meta.append({"pair": p, "defect": i, "marker": j, "candidate": r, "kind": kind})
    res = T.run_conditions(net, lb, ub, conds, sorted({m["marker"] for m in meta}), run.path(f"{tag}_shards"),
                           task_size=16, nproc=cfg["labels"]["nproc_beside_gpu"], log=run.root / "logs" / f"{tag}.log")
    W = dict(zip(info["markers"], info["W_markers"]))
    pos = {int(j): a for a, j in enumerate(sorted({m["marker"] for m in meta}))}
    vh = np.array([res["values"][2 * q, pos[m["marker"]]] for q, m in enumerate(meta)])
    vd = np.array([res["values"][2 * q + 1, pos[m["marker"]]] for q, m in enumerate(meta)])
    ph = np.array([res["prov"][2 * q, pos[m["marker"]]] for q, m in enumerate(meta)])
    pd_ = np.array([res["prov"][2 * q + 1, pos[m["marker"]]] for q, m in enumerate(meta)])
    w = np.array([W[m["marker"]] for m in meta])
    np.savez(run.path(f"{tag}.npz"), h=vh / w, d=vd / w, prov_h=ph, prov_d=pd_,
             pair=np.array([m["pair"] for m in meta]), defect=np.array([m["defect"] for m in meta]),
             marker=np.array([m["marker"] for m in meta]), candidate=np.array([m["candidate"] for m in meta]),
             kind=np.array([m["kind"] for m in meta]))
    T.save_json(run.path(f"{tag}_pairs.json"), {"pairs": [[int(i), int(a)] for i, a in pairs]})
    run.log(st, f"{tag}: {len(pairs)} pairs, {len(meta)} candidates, {res['n_solves']} LPs; "
                f"infeasible healthy {int((ph == T.INFEASIBLE).sum())}, defect {int((pd_ == T.INFEASIBLE).sum())}")
    run.finish(st, {"pairs": len(pairs), "candidates": len(meta)})


# ---------------------------------------------------------------- stage: label arbitrary perturbations (verifier loop)

def stage_label(run: Run, spec_path: str, out_path: str) -> None:
    """Exact labels for perturbations listed in a JSON file: [{rxns, type: closed|forced, markers}], forced sets get
    their own z first. Writes normalised values (NaN where not requested or infeasible)."""
    cfg = run.cfg
    info = load_network_stage(run, "redhuman")
    net, lb, ub, f = setup_network(cfg, "redhuman")
    spec = json.loads(Path(spec_path).read_text())
    nproc = cfg["labels"]["nproc"]
    forced = {str(i): sp["rxns"] for i, sp in enumerate(spec) if sp["type"] == "forced"}
    caps = P.gene_capacities(net, lb, ub, forced, nproc) if forced else {}
    conds, zs, ss = [], [], []
    for i, sp in enumerate(spec):
        mk = tuple(int(j) for j in sp["markers"])
        if sp["type"] == "forced":
            zp, zm, _ = caps[str(i)]
            if np.isfinite(zp) and np.isfinite(zm) and max(zp, zm) > cfg["protocol"]["zmin"]:
                s = 1.0 if zp >= zm else -1.0
                z = max(zp, zm)
                conds.append(T.Condition(forced=tuple(sp["rxns"]), s=s, rhs=cfg["protocol"]["min_frac"] * z, markers=mk))
                zs.append(z); ss.append(s)
                continue
        conds.append(T.Condition(closed=tuple(sp["rxns"]), markers=mk))
        zs.append(np.nan); ss.append(1.0)
    allm = sorted({j for c in conds for j in c.markers})
    res = T.run_conditions(net, lb, ub, conds, allm, Path(out_path + "_shards"), task_size=16, nproc=nproc,
                           log=run.root / "logs" / "label.log")
    W = dict(zip(info["markers"], info["W_markers"]))
    W[net.biomass] = f
    Wv = np.array([W[j] for j in allm])
    vals = np.where(np.isin(res["prov"], [T.SOLVED, T.CERTIFIED, T.COLD]), res["values"] / Wv[None, :], np.nan)
    np.savez(out_path, values=np.clip(vals, -1, 1), markers=np.array(allm), z=np.array(zs), s=np.array(ss),
             kind=np.array([("forced" if c.forced else "closed") for c in conds]))
    run.log("label", f"labelled {len(conds)} perturbations, {res['n_solves']} LPs")


# ---------------------------------------------------------------- stage: in-run checks (scale invariance, medium)

def stage_checks(run: Run) -> None:
    """Scale invariance of the cap-free protocol (nutrient cap x10 scales every value x10) and the PKU signature under
    the first probe's medium (every uptake <= 1, original secretion bounds), both recomputed inside the run."""
    cfg, st = run.cfg, "checks"
    info = load_network_stage(run, "redhuman")
    defects = defects_from(info)
    named = cfg["exam"]["named_genes"]
    sel = [next(d for d in defects if g in d.genes) for g in named.values()]
    markers = info["markers"][:24]
    a = np.load(run.path("atlas_redhuman.npz"))
    pos = {d.id: i for i, d in enumerate(defects)}
    out: dict[str, Any] = {}
    net = P.load_network("redhuman", net_path(cfg, "redhuman"))
    lb, ub = P.cap_free_bounds(net, 10.0)
    lb, ub, f10 = P.with_growth_floor(net, lb, ub, cfg["protocol"]["growth_floor"])
    caps = P.gene_capacities(net, lb, ub, {d.id: list(d.rxns) for d in sel}, 6)
    sel10 = [P.Defect(d.id, d.rxns, d.genes, max(caps[d.id][0], caps[d.id][1]), d.s) for d in sel]
    res = T.run_conditions(net, lb, ub, T.atlas_conditions(sel10, cfg["protocol"]["min_frac"]), markers,
                           run.path("checks_shards", "cap10"), task_size=2, nproc=6, log=run.root / "logs" / "checks.log")
    A10 = T.atlas_arrays(res, len(sel10))
    rows = [pos[d.id] for d in sel]
    H1, D1 = a["H"][rows][:, :24], a["D"][rows][:, :24]
    ok = np.abs(H1) > 1e-9
    out["scale"] = {"growth_ratio": f10 / json.loads(run.path("network_redhuman.json").read_text())["growth_max"],
                    "z_ratio": [d10.z / d.z for d10, d in zip(sel10, sel)],
                    "max_dev_H": float(np.max(np.abs(A10["H"][ok] / (10 * H1[ok]) - 1))),
                    "max_dev_D": float(np.max(np.abs(A10["D"][np.abs(D1) > 1e-9] / (10 * D1[np.abs(D1) > 1e-9]) - 1)))}
    # the first probe's medium: every uptake <= 1, secretion as in the model (100), internal bounds as in the model
    lbp, ubp = net.lb0.copy(), net.ub0.copy()
    for k, j in enumerate(net.ex):
        if net.ex_sign[k] < 0:
            lbp[j] = max(lbp[j], -1.0)
        else:
            ubp[j] = min(ubp[j], 1.0)
    lbp, ubp, fp = P.with_growth_floor(net, lbp, ubp, cfg["protocol"]["growth_floor"])
    pah = sel[0]
    cp = P.gene_capacities(net, lbp, ubp, {"PAH": list(pah.rxns)}, 1)["PAH"]
    pahp = P.Defect("PAH", pah.rxns, pah.genes, max(cp[0], cp[1]), pah.s)
    focus = [j for j, m in zip(info["markers"], info["marker_mets"]) if m in cfg["markers"]["pku_family"] + [cfg["markers"]["tyr"], cfg["markers"]["hpp"], cfg["markers"]["bh4"], cfg["markers"]["bh2"]]]
    wtp = P.wild_type_maxima(net, lbp, ubp, focus, 2)
    resp = T.run_conditions(net, lbp, ubp, T.atlas_conditions([pahp], cfg["protocol"]["min_frac"]), focus,
                            run.path("checks_shards", "probe"), task_size=2, nproc=1, log=run.root / "logs" / "checks.log")
    Wp = wtp["W"]
    Ap = T.atlas_arrays(resp, 1)
    mets = [info["marker_mets"][info["markers"].index(j)] for j in focus]
    i_pah = pos[pah.id]
    cols = [info["markers"].index(j) for j in focus]
    out["medium"] = {"z_PAH_probe": pahp.z, "z_PAH_capfree": pah.z, "growth_probe": fp,
                     "markers": mets, "probe": {"h": (Ap["H"][0] / Wp).tolist(), "d": (Ap["D"][0] / Wp).tolist()},
                     "capfree": {"h": (a["H"][i_pah, cols] / a["W"][cols]).tolist(), "d": (a["D"][i_pah, cols] / a["W"][cols]).tolist()}}
    T.save_json(run.path("checks.json"), out)
    run.log(st, f"scale invariance: growth x{out['scale']['growth_ratio']:.6f}, max deviation H {out['scale']['max_dev_H']:.1e}, D {out['scale']['max_dev_D']:.1e}; "
                f"PAH z probe {pahp.z:.3f} vs cap-free {pah.z:.3f}")
    run.finish(st, {"scale": out["scale"]["max_dev_H"]})


# ---------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage")
    ap.add_argument("--config", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--kind", default="redhuman")
    ap.add_argument("--max-defects", type=int, default=None)
    ap.add_argument("--spec", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(v, "1")
    run = Run(a.run, a.config)
    if a.stage == "network":
        stage_network(run, a.kind)
    elif a.stage == "pilot":
        stage_pilot(run)
    elif a.stage == "atlas":
        stage_atlas(run, a.kind, a.max_defects)
    elif a.stage == "splits":
        stage_splits(run)
    elif a.stage == "qa":
        stage_qa(run, a.kind)
    elif a.stage == "l2":
        stage_l2(run)
    elif a.stage == "l6":
        stage_l6(run)
    elif a.stage == "l4":
        stage_l4(run)
    elif a.stage == "checks":
        stage_checks(run)
    elif a.stage == "label":
        stage_label(run, a.spec, a.out)
    else:
        raise SystemExit(f"unknown stage {a.stage}")


if __name__ == "__main__":
    main()
