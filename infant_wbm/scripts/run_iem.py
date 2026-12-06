"""P1: run the authors' PKU knockout analyses with the port and compare them with their stored results.

Cases (day 1, as the authors ran them, except table2):
  nbs    timepointIEMAnalysis, all newborn-screening markers (30 for male as in NBS_IEMTable_male.mat, 29 for female
         as in the live script's stored output)
  pku2   timepointIEMAnalysis, phe_L;tyr_L
  diet   IEMDietaryTreatment on the day-1 model: Phe arms (-25, -50, -60, -75 % of the -10 lower bound, marker phe_L)
         and Tyr arms (+10, +20, +25 % of the -1.5 lower bound, marker tyr_L)
  table2 timepointIEMAnalysis at several timepoints (--days, default 1,90,180; --markers pku2|nbs). --mode corrected
         builds the model of each day; --mode bug reproduces the driver, which builds infantWBM(sex, i) with the loop
         index i (days 1, 2, 3) and applies the Tyr override only when the timepoint is 1

Sweeps (any case): --min-frac (the healthy fraction of the maximal PAH flux, 0.75 in the paper) and --tyr-lb (the
diet Tyr lower bound the drivers set, -1.5).

Day models are either rebuilt with the port (`--model built`, infantWBM(sex, day): 3.3 kg male, 3.2 kg female on
day 1) or the authors' stored ones (`--model stored`, Dataverse <sex>_day_<day>.mat).

Usage:
    uv run python scripts/run_iem.py nbs --sex male [--model built] [--solver highs] [--cold]
    uv run python scripts/run_iem.py table2 --sex female --mode bug --days 1,90,180
    uv run python scripts/run_iem.py pku2 --sex female --min-frac 0.9
Writes results/p1/iem/<case>_<sex>_<model>[_<options>].json and prints the comparison.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.io as sio

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.analysis import iem  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.paths import raw_dir, results_dir  # noqa: E402

PAPER = raw_dir() / "infant-WBM-paper"
DATAVERSE = {"female": "SGQUEH_female_infant_WBMs", "male": "ECAJUW_male_infant_WBMs"}
PHE_ARMS = [-0.25, -0.5, -0.6, -0.75]
TYR_ARMS = [0.1, 0.2, 0.25]


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


_BASE: dict = {}


def day_model(sex: str, day: int, source: str):
    """infantWBM(sex, day), rebuilt by the port ("built") or the authors' Dataverse file ("stored")."""
    if source == "stored":
        return load_mat_model(raw_dir() / "dataverse" / DATAVERSE[sex] / f"{sex}_day_{day}.mat")
    from pku_wbm.build.day_model import infant_wbm
    if sex not in _BASE:
        _BASE[sex] = load_mat_model(PAPER / "models" / ("babyBoy.mat" if sex == "male" else "babyGirl.mat"))
    m = infant_wbm(_BASE[sex], sex, day)
    m.id = f"{sex}_day_{day}_built"
    return m


def targets(case: str, sex: str) -> list[dict]:
    """The authors' tables for a case: [{"label", "rows": [[gene, rxn, healthy, disease], ...]}]."""
    mlx = json.loads((results_dir() / "p1" / "authors_iem_tables_mlx.json").read_text())
    by_line = {}
    for t in mlx:
        by_line.setdefault(t["line"], []).append(t["rows"])
    if case == "nbs" and sex == "male":
        t = sio.loadmat(PAPER / "results/3_5_Results/NBS_IEMTable_male.mat", squeeze_me=True)["IEMTable"]
        rows = [[str(np.asarray(x).ravel()[0]) if np.size(x) else "" for x in r] for r in t]
        return [{"label": "NBS_IEMTable_male.mat", "rows": rows}]
    if case == "nbs":
        return [{"label": "InfantWBM.mlx output, line 78", "rows": by_line[78][0]}]
    if case == "pku2" and sex == "female":
        return [{"label": "InfantWBM.mlx output, line 107", "rows": by_line[107][0]}]
    if case == "diet" and sex == "female":
        return ([{"label": f"Phe arm {p:+g}", "rows": r} for p, r in zip(PHE_ARMS, by_line[144])] +
                [{"label": f"Tyr arm {p:+g}", "rows": r} for p, r in zip(TYR_ARMS, by_line[153])])
    return []


def compare(ours: list[list[str]], theirs: list[list[str]]) -> list[dict]:
    t = {r[1]: r for r in theirs}
    out = []
    for _, rxn, h, d in ours:
        th, td = (t[rxn][2], t[rxn][3]) if rxn in t else ("-", "-")
        rel = []
        for a, b in ((h, th), (d, td)):
            try:
                fa, fb = float(a), float(b)
                rel.append(abs(fa - fb) / max(abs(fb), 1e-12) if fb != 0 else abs(fa))
            except ValueError:
                rel.append(0.0 if a == b else float("nan"))
        out.append(dict(rxn=rxn, ours_healthy=h, ours_disease=d, theirs_healthy=th, theirs_disease=td,
                        same_text=(h == th and d == td), max_rel=max(rel)))
    return out


def markers_for(name: str, sex: str) -> list[str]:
    if name == "nbs":
        return iem.NBS_MARKERS_30 if sex == "male" else iem.NBS_MARKERS
    return ["phe_L", "tyr_L"]


def run_case(case: str, sex: str, args) -> list[dict]:
    method = args.method or ("simplex" if args.solver == "highs" else "barrier")
    opts = dict(solver=args.solver, warm=not args.cold, time_limit=args.time_limit, method=method,
                inf_bound=args.inf_bound if args.solver == "highs" and args.inf_bound > 0 else None)
    setup = dict(solver=args.solver, time_limit=args.time_limit, tyr_lb=args.tyr_lb)
    analysis = dict(causal=1, min_frac=args.min_frac, log=log, **opts)
    runs = []
    if case in ("nbs", "pku2", "table2"):
        days = [int(d) for d in args.days.split(",")] if case == "table2" else [1]
        markers = markers_for(case if case != "table2" else args.markers, sex)
        for i, timepoint in enumerate(days, start=1):
            built_day = i if (case == "table2" and args.mode == "bug") else timepoint
            t = time.time()
            model = day_model(sex, built_day, args.model)
            log(f"model {model.id}: {model.n_mets} x {model.n_rxns}, coupling {0 if model.C is None else model.C.shape[0]} rows "
                f"({time.time() - t:.0f}s); timepoint {timepoint}")
            m, f = iem.timepoint_setup(model, sex, timepoint, **setup)
            log(f"setup: max Whole f = {f:.10f}")
            r = iem.perform_iem_analysis(m, iem.PAH, markers, **analysis)
            label = case if case != "table2" else f"timepoint {timepoint} (model day {built_day})"
            runs.append(dict(label=label, timepoint=timepoint, model_day=built_day, f=f, result=r))
    else:
        model = day_model(sex, 1, args.model)
        for target, marker, arms in (("Diet_EX_phe_L[d]", "phe_L", PHE_ARMS), ("Diet_EX_tyr_L[d]", "tyr_L", TYR_ARMS)):
            for p in arms:
                m, f = iem.diet_treatment_setup(model, sex, target, p, **setup)
                log(f"setup {marker} {p:+g}: max Whole f = {f:.10f}")
                r = iem.perform_iem_analysis(m, iem.PAH, [marker], **analysis)
                runs.append(dict(label=f"{marker.split('_')[0].capitalize()} arm {p:+g}", f=f, result=r))
    return runs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["nbs", "pku2", "diet", "table2"])
    ap.add_argument("--days", default="1,90,180", help="table2: the timepoints")
    ap.add_argument("--mode", default="corrected", choices=["corrected", "bug"], help="table2: model of each day, or "
                    "the driver's loop-index models")
    ap.add_argument("--markers", default="pku2", choices=["pku2", "nbs"], help="table2: marker set")
    ap.add_argument("--min-frac", type=float, default=0.75, help="healthy fraction of the maximal PAH flux")
    ap.add_argument("--tyr-lb", type=float, default=-1.5, help="diet Tyr lower bound set by the drivers")
    ap.add_argument("--sex", default="female", choices=["female", "male"])
    ap.add_argument("--model", default="built", choices=["built", "stored"])
    ap.add_argument("--solver", default="highs")
    ap.add_argument("--cold", action="store_true", help="solve every LP from scratch (no warm start)")
    ap.add_argument("--method", default=None, help="first-solve method (default: HiGHS dual simplex, whose IPM stalls "
                    "on these LPs; Gurobi barrier)")
    ap.add_argument("--time-limit", type=float, default=3600)
    ap.add_argument("--inf-bound", type=float, default=1e6, help="HiGHS: treat |bound| >= this as infinite (exact, "
                    "see HighsSession); 0 keeps every bound")
    args = ap.parse_args()

    t0 = time.time()
    runs = run_case(args.case, args.sex, args)
    default_params = args.min_frac == 0.75 and args.tyr_lb == -1.5
    tg = {t["label"]: t["rows"] for t in targets(args.case, args.sex)} if default_params else {}
    out_runs = []
    for run, (tlabel, trows) in zip(runs, list(tg.items()) or [(None, [])] * len(runs)):
        r: iem.IEMResult = run["result"]
        cmp = compare(r.table, trows) if trows else []
        out_runs.append(dict(label=run["label"], target=tlabel, f=run["f"], timepoint=run.get("timepoint"),
                             model_day=run.get("model_day"), iem_rxns=r.iem_rxns, missing=r.missing,
                             rows=r.solution.rows, table=r.table, z=r.solution.z, lb_dummy=r.solution.lb_dummy,
                             whole_disease=r.solution.whole_disease, lps=r.solution.lps, comparison=cmp))
        log(f"== {run['label']} vs {tlabel}: z = {r.solution.z}, lb(D) = {r.solution.lb_dummy}, "
            f"Whole(KO) = {r.solution.whole_disease}; {iem.timing(r.solution)}")
        for c in cmp:
            flag = "ok " if c["same_text"] else ("~  " if c["max_rel"] <= 1e-4 else "XX ")
            log(f"   {flag}{c['rxn']:16s} ours {c['ours_healthy']:>10s} -> {c['ours_disease']:>10s}   "
                f"theirs {c['theirs_healthy']:>10s} -> {c['theirs_disease']:>10s}   rel {c['max_rel']:.2e}")
        if not cmp:
            for row in r.table:
                log(f"   {row}")
    tags = [args.case, args.sex, args.model]
    if args.case == "table2":
        tags += [args.mode, args.markers, "days" + args.days.replace(",", "-")]
    if args.min_frac != 0.75:
        tags.append(f"f{args.min_frac:g}")
    if args.tyr_lb != -1.5:
        tags.append(f"tyr{args.tyr_lb:g}")
    if args.cold:
        tags.append("cold")
    out = results_dir() / "p1" / "iem" / ("_".join(tags) + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(case=args.case, sex=args.sex, model=args.model, solver=args.solver,
                                   min_frac=args.min_frac, tyr_lb=args.tyr_lb, mode=args.mode if args.case == "table2"
                                   else None,
                                   warm=not args.cold, seconds=round(time.time() - t0, 1), runs=out_runs),
                              indent=1, default=float))
    log(f"wrote {out} ({time.time() - t0:.0f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
