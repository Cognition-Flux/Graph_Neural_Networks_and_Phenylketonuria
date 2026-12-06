"""P1 QP regression against QPInfants (results/3_3_Results/<sex>_QP_fluxes_final.mat).

QPInfants, per day i in 1, 30, 60, 90, 120, 150, 180: model = infantWBM(sex, i) (weight 3.3/3.2 kg on day 1, else
round(reference weight(i-1)/1000, 4)); v_Whole fixed at QPgrowth.<sex>(i); minimise ½‖v‖² (the authors' minNorm 1e-6
scales the same objective, so the argmin is the same). The solution is unique, so fluxes can be compared directly.

Checks per day: the authors' vector is feasible in the rebuilt model; our QP solution matches it (relative 1e-4
where |v| > 1, absolute 1e-4 otherwise). The female file was made with other whole-body values than QPgrowth.female
(see the discrepancy register), so its days are solved with v_Whole fixed at the stored value instead.

Usage:
    uv run python scripts/regress_qp.py male [--days 1,30] [--solver piqp] [--form rows]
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
from pku_wbm.build.day_model import create_newborn  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.lp.container import from_model, from_model_fixed_whole  # noqa: E402
from pku_wbm.lp.qp import solve_qp  # noqa: E402
from pku_wbm.build.paper_inputs import infant_wbm_weight  # noqa: E402
from pku_wbm.paths import raw_dir, results_dir  # noqa: E402

from regress_growth import matlab_names, violations  # noqa: E402

PAPER = raw_dir() / "infant-WBM-paper"
DAYS = [1, 30, 60, 90, 120, 150, 180]
ANCHORS = ["Whole_body_objective_rxn", "Diet_EX_h2o[d]", "EX_h2o[u]", "EX_h2o[a]", "EX_h2o[sw]",
           "Excretion_EX_h2o[fe]", "Brain_ATPS4m", "Heart_ATPS4m", "Muscle_ATPS4m", "Liver_ATPS4m"]


def infant_weight(sex: str, day: int) -> float:
    return infant_wbm_weight(sex, day)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sex", choices=["female", "male"])
    ap.add_argument("--days", default=",".join(map(str, DAYS)))
    ap.add_argument("--solver", default="piqp")
    ap.add_argument("--form", default="bounds", choices=["rows", "lifted", "bounds"],
                    help="coupling as rows, lifted rows, or (v_Whole being fixed) the exact column bounds")
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--eps", type=float, default=1e-8, help="interior-point tolerances (Clarabel/PIQP)")
    ap.add_argument("--polish", action="store_true", help="active-set polish of the interior-point solution")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    qp_growth = sio.loadmat(PAPER / "results/3_3_Results/QPgrowth.mat", squeeze_me=True,
                            struct_as_record=False)["QPgrowth"]
    rate = np.asarray(getattr(qp_growth, args.sex), float).ravel()
    ref = sio.loadmat(PAPER / f"results/3_3_Results/{args.sex}_QP_fluxes_final.mat", squeeze_me=True,
                      struct_as_record=False)["QP"]
    V = np.asarray(ref.v, float)
    rxns = [str(x) for x in np.asarray(ref.rxns).ravel()]
    base = load_mat_model(PAPER / "models" / ("babyBoy.mat" if args.sex == "male" else "babyGirl.mat"))
    out_dir = results_dir() / "p1" / "qp"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = []
    tag = f"{args.solver}_{args.form}_eps{args.eps:g}{'_polished' if args.polish else ''}"
    for day in map(int, args.days.split(",")):
        t0 = time.time()
        weight = infant_weight(args.sex, day)
        cb = create_newborn(base, args.sex, weight, day).mm.to_cbmodel(f"{args.sex}_day_{day}")
        if rxns != matlab_names(cb.rxns):
            raise RuntimeError("reaction order differs from the authors' QP file")
        w = cb.rxn("Whole_body_objective_rxn")
        v_ref = V[day - 1]
        whole = rate[day - 1] if args.sex == "male" else v_ref[w]
        cb.lb[w] = cb.ub[w] = whole
        feas = violations(cb, v_ref)
        lp = (from_model_fixed_whole(cb, w, whole) if args.form == "bounds" else from_model(cb, coupling=args.form))
        lp.obj[:] = 0.0
        lp.maximize = False
        lp.qdiag = np.zeros(lp.n_cols)
        lp.qdiag[:lp.n_rxn] = 1.0
        sol = solve_qp(lp, args.solver, eps=args.eps, threads=args.threads, verbose=args.verbose,
                       polish_solution=args.polish)
        row = dict(sex=args.sex, day=day, weight_kg=weight, whole=float(whole), solver=args.solver, form=args.form,
                   eps=args.eps, polish=args.polish, solve_info=sol.info,
                   status=sol.status, raw_status=sol.raw_status, seconds=round(sol.seconds, 1),
                   authors_vector=feas)
        if sol.ok:
            v = sol.x[:cb.n_rxns]
            diff = np.abs(v - v_ref)
            big = np.abs(v_ref) > 1
            bad = np.where(big, diff / np.maximum(np.abs(v_ref), 1e-300) > 1e-4, diff > 1e-4)
            row.update(norm_ours=float(v @ v), norm_authors=float(v_ref @ v_ref), n_mismatch=int(bad.sum()),
                       max_abs_diff=float(diff.max()), max_rel_diff_big=float((diff[big] / np.abs(v_ref[big])).max()),
                       violation=sol.violation, ours_feasible=violations(cb, v),
                       worst=[(rxns[i], float(v[i]), float(v_ref[i])) for i in np.argsort(-diff)[:10]],
                       anchors={a: (float(v[cb.rxn(a)]), float(v_ref[cb.rxn(a)])) for a in ANCHORS if a in cb.rxn_index})
            np.save(out_dir / f"qp_{args.sex}_day{day}_{tag}.npy", v)
        summary.append(row)
        print(json.dumps(row, default=float), flush=True)
        print(f"day {day}: {time.time() - t0:.0f}s", flush=True)
    path = out_dir / f"qp_{args.sex}_{tag}.json"
    path.write_text(json.dumps(summary, indent=1, default=float))
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
