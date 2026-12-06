"""P0 solver benchmark on the authors' infant day models (and optionally the Human2 adult WBM).

Problems per model:
  growth   max v_Whole within the model's bounds                     forms: rows, lifted, lazy, trust
  iem      the first LP of checkIEM_WBM: max Σ v(PAH reactions) with the Phe/Tyr blood demands present and
           v_Whole in [model lb, growth optimum]                        forms: rows, lifted
  qp       v_Whole fixed at the growth optimum, min ½‖v‖²              form: bounds (Clarabel, + active-set polish;
                                                                       Gurobi barrier)

HiGHS methods: ipm, simplex, and the same with "_inf" (COBRA's ±1e6 bounds passed as infinite; exact, see
HighsSession).

Writes one TSV row per (model, problem, form, solver, method) to results/bench/bench_lp.tsv (appends).

Usage:
    uv run python scripts/bench_lp.py MODEL.mat [MODEL.mat ...] [--solvers highs,gurobi] [--problems growth,iem]
        [--time-limit 1800] [--threads 0]
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.analysis import iem  # noqa: E402
from pku_wbm.lp.container import from_model, from_model_fixed_whole  # noqa: E402
from pku_wbm.lp.qp import solve_qp  # noqa: E402
from pku_wbm.lp.lazy import lazy_coupled_lp, solve_growth, solve_lazy  # noqa: E402
from pku_wbm.lp.solvers import solve  # noqa: E402
from pku_wbm.paths import results_dir  # noqa: E402

FIELDS = ["utc", "model", "problem", "form", "solver", "method", "status", "objective", "seconds", "build_s",
          "rows", "cols", "nnz", "max_row_violation", "max_col_violation", "coupling_violation", "note"]
METHODS = {"highs": ["ipm", "simplex", "ipm_inf", "simplex_inf"], "gurobi": ["barrier", "dual"]}
QP_METHODS = {"clarabel": ["ipm", "ipm+polish"], "gurobi": ["barrier"]}


def whole_name(model) -> str:
    return next(r for r in model.rxns if r.startswith("Whole_body_objective"))


def add_demand(lp, model, met: str) -> int:
    """Append DM_<met>: met -> (0, 1000) and make it the only objective (maximise)."""
    i = model.met(met)
    col = sp.csr_matrix(([-1.0], ([i], [0])), shape=(lp.n_rows, 1))
    j = lp.add_cols(col, 0.0, 1000.0, 0.0, [f"DM_{met}"])[0]
    lp.obj[:] = 0.0
    lp.obj[j] = 1.0
    lp.maximize = True
    return j


def coupling_violation(model, x) -> float:
    if model.C is None or x is None:
        return float("nan")
    cx = model.C @ x[:model.n_rxns]
    lo = np.where(model.dsense == "L", -np.inf, model.d)
    hi = np.where(model.dsense == "G", np.inf, model.d)
    return float(np.maximum(lo - cx, cx - hi).max(initial=0.0))


def run_case(writer, fh, model, name, problem, form, solver, method, build, opts, note=""):
    t0 = time.time()
    try:
        lp, extra = build()
        build_s = time.time() - t0
        if form == "lazy":
            sol, info = solve_lazy(model, lp, extra, solver, method=method, **opts)
            note = (note + f" rounds={info['rounds']} added={info['rows_added']}").strip()
        elif form == "trust":
            sol, info = solve_growth(model, extra["whole"], extra["w_lo"], extra["w_hi"], guess=extra["guess"],
                                     solver=solver, method=method, **opts)
            note = (note + " " + " ".join(f"[h={r['trust_region']:.5f} rounds={r['rounds']} added={r['rows_added']}]"
                                          for r in info["solves"])).strip()
        elif problem == "qp":
            sol = solve_qp(lp, solver, polish_solution=method.endswith("polish"),
                           time_limit=opts.get("time_limit"))
            if sol.info:
                note = (note + f" polish={sol.info}").strip()
        else:
            base, inf = (method[:-4], 1e6) if method.endswith("_inf") else (method, None)
            sol = solve(lp, solver, method=base, **opts, **({"inf_bound": inf} if inf else {}))
            if sol.retries:
                note = (note + f" inf-bound retries={sol.retries}").strip()
        row = dict(status=sol.status, objective=sol.objective, seconds=round(sol.seconds, 2),
                   max_row_violation=sol.violation.get("max_row_violation"),
                   max_col_violation=sol.violation.get("max_col_violation"),
                   coupling_violation=coupling_violation(model, sol.x))
        dims = dict(rows=lp.n_rows, cols=lp.n_cols, nnz=lp.A.nnz) if lp is not None else {}
    except Exception as exc:  # record and continue
        build_s, row, dims = time.time() - t0, dict(status=f"error: {exc!r}"[:200]), {}
        sol = None
    out = dict(utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), model=name, problem=problem,
               form=form, solver=solver, method=method, build_s=round(build_s, 2), note=note, **row, **dims)
    writer.writerow(out)
    fh.flush()
    print(" | ".join(f"{k}={out.get(k)}" for k in ("model", "problem", "form", "solver", "method", "status",
                                                    "objective", "seconds", "coupling_violation", "note")),
          flush=True)
    return sol


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="+")
    ap.add_argument("--solvers", default="highs")
    ap.add_argument("--problems", default="growth,iem")
    ap.add_argument("--forms", default="rows,lifted,lazy,trust,bounds")
    ap.add_argument("--guess", type=float, default=None, help="trust-region guess for growth (default: rows optimum "
                    "rounded to 4 decimals, as the previous day's rounded factor would be)")
    ap.add_argument("--time-limit", type=float, default=1800)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--out", default=str(results_dir() / "bench" / "bench_lp.tsv"))
    args = ap.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    new = not out.exists()
    fh = out.open("a", newline="")
    writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
    if new:
        writer.writeheader()
    opts = {"time_limit": args.time_limit, **({"threads": args.threads} if args.threads else {})}
    solvers, problems, forms = args.solvers.split(","), args.problems.split(","), set(args.forms.split(","))

    for path in args.models:
        t = time.time()
        model = load_mat_model(path)
        name = Path(path).stem
        print(f"{name}: S {model.S.shape} C {None if model.C is None else model.C.shape} loaded in "
              f"{time.time() - t:.1f}s; repairs {len(model.repairs)}", flush=True)
        whole = whole_name(model)
        w = model.rxn(whole)
        w_lo, w_hi = float(model.lb[w]), float(model.ub[w])
        model.c[:] = 0.0
        model.c[w] = 1.0
        model.osense = -1
        growth_opt = None

        for solver in solvers:
            for method in METHODS[solver]:
                if "growth" in problems:
                    for form in ("rows", "lifted", "lazy", "trust"):
                        if form not in forms:
                            continue
                        if form == "trust":
                            guess = args.guess or (round(growth_opt, 4) if growth_opt else 1.0)
                            build = (lambda g=guess: (None, {"whole": whole, "w_lo": w_lo, "w_hi": w_hi,
                                                             "guess": g}))
                        elif form == "lazy":
                            build = (lambda: lazy_coupled_lp(model, whole, w_lo, w_hi))
                        else:
                            build = (lambda f=form: (from_model(model, coupling=f), None))
                        sol = run_case(writer, fh, model, name, "growth", form, solver, method, build, opts,
                                       note=f"Whole in [{w_lo}, {w_hi}]")
                        if sol is not None and sol.ok and growth_opt is None:
                            growth_opt = sol.objective
                if "iem" in problems and growth_opt is not None:
                    for form in ("rows", "lifted"):
                        if form not in forms:
                            continue

                        def build(f=form):
                            rules = model.str_field("grRules")
                            rx = iem.get_rxns_from_gene(rules, iem.PAH, causal=1)
                            prob = iem.build_iem_lp(model, ["phe_L[bc]", "tyr_L[bc]"], rx, coupling=f)
                            lp = prob.lp
                            lp.col_ub[prob.whole] = growth_opt
                            lp.obj[:] = 0.0
                            lp.obj[prob.dummy] = 1.0
                            lp.maximize = True
                            return lp, None

                        run_case(writer, fh, model, name, "iem", form, solver, method, build, opts,
                                 note=f"max sum PAH; Whole in [{w_lo}, {growth_opt:.7f}]")
        if "qp" in problems and growth_opt is not None:
            for qsolver in [s_ for s_ in ("clarabel", "gurobi") if s_ in solvers or s_ == "clarabel"]:
                for method in QP_METHODS[qsolver]:
                    def build_qp():
                        lp = from_model_fixed_whole(model, w, growth_opt)
                        lp.obj[:] = 0.0
                        lp.maximize = False
                        lp.qdiag = np.ones(lp.n_cols)
                        return lp, None
                    run_case(writer, fh, model, name, "qp", "bounds", qsolver, method, build_qp, opts,
                             note=f"Whole fixed at {growth_opt:.7f}; min 1/2 |v|^2")
    fh.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
