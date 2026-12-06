"""P1: run the authors' PKU knockout analyses with the port and compare them with their stored results.

Cases (day 1, as the authors ran them, except table2):
  nbs    timepointIEMAnalysis, all newborn-screening markers (30 for male as in NBS_IEMTable_male.mat, 29 for female
         as in the live script's stored output)
  pku2   timepointIEMAnalysis, phe_L;tyr_L
  diet   IEMDietaryTreatment on the day-1 model: Phe arms (-25, -50, -60, -75 % of the -10 lower bound, marker phe_L)
         and Tyr arms (+10, +20, +25 % of the -1.5 lower bound, marker tyr_L)
  table2 timepointIEMAnalysis at several timepoints (--days, default 1,90,180; --markers pku2|pku|nbs). --mode corrected
         builds the model of each day; --mode bug reproduces the driver, which builds infantWBM(sex, i) with the loop
         index i (days 1, 2, 3) and applies the Tyr override only when the timepoint is 1

  micro  the setup of Moghimi et al. 2026 on a stored model (--model-file: a germ-free day model or one of their
         host–microbiome models): v_Whole fixed at 1, Phe lb -10, Tyr lb -1.5, one analysis per marker

Sweeps (any case): --min-frac (the healthy fraction of the maximal PAH flux, 0.75 in the paper) and --tyr-lb (the
diet Tyr lower bound the drivers set, -1.5).

Day models are either rebuilt with the port (`--model built`, infantWBM(sex, day): 3.3 kg male, 3.2 kg female on
day 1) or the authors' stored ones (`--model stored`, Dataverse <sex>_day_<day>.mat).

Networks: `--network recon3d` is the authors' network; `--network humangem` runs the same protocol on the model
re-expressed in Human-GEM v2.1.1 terms (`pku_wbm.build.translate`: `--replace` chooses how much Human-GEM
stoichiometry is taken, `--gate-pah` closes PAH reactions in organs where HPA shows no PAH expression). Marker sets:
`--markers pku` adds the phenylketone markers to Phe and Tyr.

LPs: by default every LP is solved cold and the biomarker LPs run in `--workers` processes (about a minute per LP
with HiGHS; see `pku_wbm.analysis.iem`). `--workers 0` uses one warm session per arm instead.

Usage:
    uv run python scripts/run_iem.py nbs --sex male [--model built] [--solver highs] [--workers 12]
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
from pku_wbm.build import translate  # noqa: E402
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
    if name == "pku":
        return list(iem.PKU_MARKERS)
    return ["phe_L", "tyr_L"]


_HG: dict = {}


def to_network(model, args):
    """The model, the PAH gene and the marker-name map of the chosen network; for humangem also the reports."""
    if args.network == "recon3d":
        return model, iem.PAH, (lambda met: met), {}
    if "hg" not in _HG:
        _HG["hg"] = translate.load_human_gem()
        _HG["ntpm"] = translate.hpa_ntpm(translate.PAH_GENE) if args.gate_pah > 0 else {}
    hg = _HG["hg"]
    t = time.time()
    new, report = translate.translate_wbm(model, hg, replace=args.replace)
    gate = translate.gate_gene(new, translate.PAH_GENE, _HG["ntpm"], args.gate_pah) if args.gate_pah > 0 else {}
    made_irreversible = []
    if args.directions != "model":
        only = None if args.directions == "humangem" else translate.reactions_with(
            new, {hg.mam(x) or x for x in iem.PKU_MARKERS + ["34hpp", "thbpt", "dhbpt", "hgentis"]})
        made_irreversible = translate.apply_human_gem_directions(new, only)
    log(f"Human-GEM {hg.version}: reaction classes {report['reactions']['classes']}; metabolite rows "
        f"{report['metabolites']['rows_before']} -> {report['metabolites']['rows_after']}; PAH kept in "
        f"{gate.get('kept', 'all organs')}; {len(made_irreversible)} reactions made irreversible "
        f"({time.time() - t:.0f}s)")
    return new, translate.PAH_GENE, (lambda met: hg.mam(met) or met), dict(
        translation=report, pah_gate=gate, made_irreversible=made_irreversible)


def analyse(model, gene, markers, analysis: dict) -> iem.IEMResult:
    """perform_iem_analysis, failing loudly if the first LP (max Σ v(PAH)) did not solve."""
    r = iem.perform_iem_analysis(model, gene, markers, **analysis)
    if r.solution.z is None:
        raise RuntimeError(f"max sum of PAH flux did not solve: {r.solution.lps[-1] if r.solution.lps else '?'}")
    return r


def known_values(path: Path, timepoint: int | None = None) -> dict:
    """LP values printed by an earlier run of the same analysis: {"z", "whole", ("Healthy"|"Disease", rxn)}.
    An LP that ran into its time limit is kept as None, so it is reported as not solved instead of solved again.
    `timepoint`: only the lines of that timepoint's block (a log of the days table holds one block per timepoint)."""
    import re
    known: dict = {}
    inside = timepoint is None
    for line in path.read_text().splitlines():
        block = re.match(r"^\S+ model .*; timepoint (\d+)$", line)
        if block and timepoint is not None:
            inside = int(block.group(1)) == timepoint
        if not inside:
            continue
        m = re.match(r"^\S+\s+(healthy|disease)\s+max (.+?)\s+(optimal|time_limit)\s+(\S+)\s+[\d.]+s", line)
        if not m:
            continue
        arm, what, status, value = m.groups()
        value = float(value) if status == "optimal" else None
        if what == "sum IEM":
            known["z"] = value
        elif what == "Whole":
            known["whole"] = value
        else:
            known[(arm.capitalize(), what)] = value
    return known


def vmh_names(table: list[list[str]], alias: dict[str, str]) -> list[list[str]]:
    """The table with marker reactions under their VMH names (DM_MAM02724[bc] -> DM_phe_L[bc])."""
    return [[g, alias.get(rxn, rxn), h, d] for g, rxn, h, d in table]


def run_case(case: str, sex: str, args) -> list[dict]:
    method = args.method or ("simplex" if args.solver == "highs" else "barrier")
    lp_opts = dict(time_limit=args.time_limit, method=method,
                   inf_bound=args.inf_bound if args.solver == "highs" and args.inf_bound > 0 else None)
    if args.workers > 1:
        lp_opts["threads"] = 1  # one core per worker process
    # the growth LP of the setup: interior point with every bound kept, the route that solved all 360 day models
    # (dual simplex without the ±1e6 bounds called the male day-1 growth LP infeasible, discrepancy register D6)
    # (HiGHS keeps one thread pool per process, so the setup must ask for the same thread count as the other LPs)
    setup = dict(solver=args.solver, tyr_lb=args.tyr_lb, time_limit=args.time_limit,
                 method=args.setup_method or ("ipm" if args.solver == "highs" else "barrier"),
                 **({"threads": lp_opts["threads"]} if "threads" in lp_opts else {}))
    analysis = dict(causal=1, min_frac=args.min_frac, log=log, solver=args.solver, warm=not args.cold,
                    workers=args.workers, **lp_opts)
    if args.workers > 0:  # the knockout max v_Whole LP is a growth LP too: same route as the setup
        analysis["whole_opts"] = {k: v for k, v in setup.items() if k not in ("solver", "tyr_lb")}
        if args.resume_log:
            if case not in ("nbs", "pku2", "pku", "table2"):
                raise SystemExit("--resume-log needs nbs, pku2, pku or table2")
            if case != "table2":  # table2 reads its log per timepoint, below
                analysis["known"] = known_values(Path(args.resume_log))
                log(f"reusing {len(analysis['known'])} LP values from {args.resume_log}")
        if args.only:
            analysis["only"] = [f"DM_{x}[bc]" for x in args.only.split(",")]
    runs = []
    if case in ("nbs", "pku2", "pku", "table2"):
        days = [int(d) for d in args.days.split(",")] if case == "table2" else [1]
        markers = markers_for(case if case != "table2" else args.markers, sex)
        for i, timepoint in enumerate(days, start=1):
            built_day = i if (case == "table2" and args.mode == "bug") else timepoint
            t = time.time()
            model = day_model(sex, built_day, args.model)
            log(f"model {model.id}: {model.n_mets} x {model.n_rxns}, coupling {0 if model.C is None else model.C.shape[0]} rows "
                f"({time.time() - t:.0f}s); timepoint {timepoint}")
            model, gene, name, extra = to_network(model, args)
            growth = "lp" if args.growth == "lp" or (args.growth == "day1" and timepoint == 1) else "skip"
            m, f = iem.timepoint_setup(model, sex, timepoint, growth=growth, **setup)
            log(f"setup: max Whole f = {f:.10f}" if f is not None else
                "setup: growth LP skipped (its bound on v_Whole changes no optimum)")
            if case == "table2" and args.resume_log and args.workers > 0:
                analysis["known"] = known_values(Path(args.resume_log), timepoint)
                log(f"reusing {len(analysis['known'])} LP values of timepoint {timepoint} from {args.resume_log}")
            try:
                r = analyse(m, gene, [name(x) for x in markers], analysis)
            except RuntimeError as e:
                if case != "table2":
                    raise
                log(f"timepoint {timepoint} left out: {e}")  # the other days are still written
                continue
            r.table = vmh_names(r.table, {f"DM_{name(x)}[bc]": f"DM_{x}[bc]" for x in markers})
            label = case if case != "table2" else f"timepoint {timepoint} (model day {built_day})"
            runs.append(dict(label=label, timepoint=timepoint, model_day=built_day, f=f, result=r, **extra))
    elif case == "micro":
        t = time.time()
        model = load_mat_model(args.model_file)
        log(f"model {Path(args.model_file).name}: {model.n_mets} x {model.n_rxns}, coupling "
            f"{0 if model.C is None else model.C.shape[0]} rows ({time.time() - t:.0f}s)")
        model, gene, name, extra = to_network(model, args)
        m = iem.fixed_whole_setup(model, 1.0, args.whole_width, args.tyr_lb)
        for marker in markers_for(args.markers, sex):
            r = analyse(m, gene, [name(marker)], analysis)
            r.table = vmh_names(r.table, {f"DM_{name(marker)}[bc]": f"DM_{marker}[bc]"})
            runs.append(dict(label=marker, f=1.0, result=r, **extra))
    else:
        model, gene, name, extra = to_network(day_model(sex, 1, args.model), args)
        for target, marker, arms in (("Diet_EX_phe_L[d]", "phe_L", PHE_ARMS), ("Diet_EX_tyr_L[d]", "tyr_L", TYR_ARMS)):
            for p in arms:
                m, f = iem.diet_treatment_setup(model, sex, target, p, growth="lp" if args.growth != "skip" else "skip",
                                                **setup)
                log(f"setup {marker} {p:+g}: " + (f"max Whole f = {f:.10f}" if f is not None else "growth LP skipped"))
                r = analyse(m, gene, [name(marker)], analysis)
                r.table = vmh_names(r.table, {f"DM_{name(marker)}[bc]": f"DM_{marker}[bc]"})
                runs.append(dict(label=f"{marker.split('_')[0].capitalize()} arm {p:+g}", f=f, result=r, **extra))
    return runs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["nbs", "pku2", "pku", "diet", "table2", "micro"])
    ap.add_argument("--model-file", default=None, help="micro: the .mat model to load")
    ap.add_argument("--whole-width", type=float, default=1e-6, help="micro: v_Whole in [1, 1 + width]")
    ap.add_argument("--network", default="recon3d", choices=["recon3d", "humangem"])
    ap.add_argument("--replace", default="protons", choices=["none", "protons", "all"], help="humangem: which "
                    "differing stoichiometries are taken from Human-GEM (all: the day models become infeasible)")
    ap.add_argument("--directions", default="model", choices=["model", "humangem-phe", "humangem"],
                    help="humangem: keep the model's reversibility, or take Human-GEM's irreversibility for the "
                    "Phe/Tyr/BH4 reactions, or for every reaction")
    ap.add_argument("--gate-pah", type=float, default=10.0, help="humangem: close PAH reactions in organs whose HPA "
                    "nTPM is below this; 0 keeps the organs of the original model")
    ap.add_argument("--days", default="1,90,180", help="table2: the timepoints")
    ap.add_argument("--mode", default="corrected", choices=["corrected", "bug"], help="table2: model of each day, or "
                    "the driver's loop-index models")
    ap.add_argument("--markers", default="pku2", choices=["pku2", "pku", "nbs"], help="table2 and micro: marker set")
    ap.add_argument("--min-frac", type=float, default=0.75, help="healthy fraction of the maximal PAH flux")
    ap.add_argument("--tyr-lb", type=float, default=-1.5, help="diet Tyr lower bound set by the drivers")
    ap.add_argument("--sex", default="female", choices=["female", "male"])
    ap.add_argument("--model", default="built", choices=["built", "stored"])
    ap.add_argument("--solver", default="highs")
    ap.add_argument("--workers", type=int, default=12, help="cold LPs in this many processes (default 12); 0 = one "
                    "warm session per arm")
    ap.add_argument("--cold", action="store_true", help="with --workers 0: a fresh session per LP")
    ap.add_argument("--method", default=None, help="first-solve method (default: HiGHS dual simplex, whose IPM stalls "
                    "on these LPs; Gurobi barrier)")
    ap.add_argument("--only", default=None, help="solve only these markers (comma-separated VMH IDs, authors' "
                    "network); the others stay in the LP and are printed as ND")
    ap.add_argument("--resume-log", default=None, help="log of an interrupted run of the same analysis: its LP "
                    "values are reused (nbs, pku2, pku)")
    ap.add_argument("--setup-method", default=None, help="method of the growth LP in the setup (default: HiGHS "
                    "interior point, Gurobi barrier)")
    ap.add_argument("--growth", default="day1", choices=["lp", "day1", "skip"], help="the setup's growth LP "
                    "(f = max v_Whole, then v_Whole <= f): always, on timepoint 1 only (default), or never. The bound "
                    "changes no optimum, and HiGHS does not finish this LP for days 90 and 180")
    ap.add_argument("--time-limit", type=float, default=3600)
    ap.add_argument("--inf-bound", type=float, default=1e6, help="HiGHS: treat |bound| >= this as infinite (exact, "
                    "see HighsSession); 0 keeps every bound")
    args = ap.parse_args()

    t0 = time.time()
    runs = run_case(args.case, args.sex, args)
    default_params = args.min_frac == 0.75 and args.tyr_lb == -1.5 and args.network == "recon3d"
    tg = {t["label"]: t["rows"] for t in targets(args.case, args.sex)} if default_params else {}
    out_runs = []
    for run, (tlabel, trows) in zip(runs, list(tg.items()) or [(None, [])] * len(runs)):
        r: iem.IEMResult = run["result"]
        cmp = compare(r.table, trows) if trows else []
        out_runs.append(dict(label=run["label"], target=tlabel, f=run["f"], timepoint=run.get("timepoint"),
                             model_day=run.get("model_day"), iem_rxns=r.iem_rxns, missing=r.missing,
                             rows=r.solution.rows, table=r.table, z=r.solution.z, lb_dummy=r.solution.lb_dummy,
                             whole_disease=r.solution.whole_disease, lps=r.solution.lps, comparison=cmp,
                             translation=run.get("translation"), pah_gate=run.get("pah_gate"),
                             made_irreversible=run.get("made_irreversible")))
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
    if args.network == "humangem":
        tags += ["hgem", args.replace, f"gate{args.gate_pah:g}"]
        if args.directions != "model":
            tags.append(args.directions)
    if args.case == "table2":
        tags += [args.mode, args.markers, "days" + args.days.replace(",", "-")]
    if args.case == "micro":
        tags = [args.case, Path(args.model_file).stem, args.markers] + tags[3:]
    if args.min_frac != 0.75:
        tags.append(f"f{args.min_frac:g}")
    if args.tyr_lb != -1.5:
        tags.append(f"tyr{args.tyr_lb:g}")
    if args.workers == 0:
        tags.append("cold" if args.cold else "warm")
    out = results_dir() / "p1" / "iem" / ("_".join(tags) + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(case=args.case, sex=args.sex, model=args.model, solver=args.solver,
                                   network=args.network, replace=args.replace if args.network == "humangem" else None,
                                   gate_pah=args.gate_pah if args.network == "humangem" else None,
                                   min_frac=args.min_frac, tyr_lb=args.tyr_lb, mode=args.mode if args.case == "table2"
                                   else None,
                                   workers=args.workers, warm=args.workers == 0 and not args.cold,
                                   seconds=round(time.time() - t0, 1), runs=out_runs),
                              indent=1, default=float))
    log(f"wrote {out} ({time.time() - t0:.0f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
