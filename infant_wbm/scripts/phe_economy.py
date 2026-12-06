"""P1 diagnostic: how much phenylalanine do the paper's day models need, compared with what breast milk provides?

NewbornsetDietConstraints raises Diet_EX_phe_L[d] to a minimum of 3 mmol/day and bounds it to [-1.2x, -0.8x], so
every day model takes 2.4-3.6 mmol Phe/day. Breast milk at the model's own milk intake holds 0.34 mmol on day 1 and
2.38 mmol on day 180. Per day model (paper mode, built as infantWBM does):

  paper      max v_Whole with the paper's Phe window
  milk       max v_Whole with the Phe window at milk level, [-1.2, -0.8] x milk Phe
  min_phe    the least Phe uptake that keeps the model feasible at v_Whole >= 1 (window opened to [-3.6, 0])

Usage:
    uv run python scripts/phe_economy.py [--sex female,male] [--days 1,2,10,30,90,180] [--workers 3]
Writes results/p1/phe_economy.tsv.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.build import paper_inputs as pi  # noqa: E402
from pku_wbm.build.day_model import create_newborn  # noqa: E402
from pku_wbm.build.diet import milk_diet  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.lp.container import from_model  # noqa: E402
from pku_wbm.lp.solvers import solve  # noqa: E402
from pku_wbm.paths import raw_dir, results_dir  # noqa: E402

from regress_qp import infant_weight  # noqa: E402

PHE_MG_PER_MMOL = 165.19
PHE = "Diet_EX_phe_L[d]"


def run(sex: str, day: int) -> list[dict]:
    base = load_mat_model(raw_dir() / "infant-WBM-paper/models" / ("babyBoy.mat" if sex == "male" else "babyGirl.mat"))
    weight = infant_weight(sex, day)
    cb = create_newborn(base, sex, weight, day).mm.to_cbmodel()
    w, p = cb.rxn("Whole_body_objective_rxn"), cb.rxn(PHE)
    milk_phe = dict(milk_diet(pi.milk_intake(day)))[PHE]
    out = []
    for case in ("paper", "milk", "min_phe"):
        lp = from_model(cb, coupling="rows")
        lp.obj[:] = 0.0
        lp.maximize = True
        if case == "milk":
            lp.col_lb[p], lp.col_ub[p] = -1.2 * milk_phe, -0.8 * milk_phe
        if case == "min_phe":
            lp.col_lb[p], lp.col_ub[p] = -3.6, 0.0
            lp.obj[p] = 1.0  # maximise Diet_EX_phe (uptake is negative): the least uptake
        else:
            lp.obj[w] = 1.0
        sol = solve(lp, "highs", method="ipm")
        phe = float(sol.x[p]) if sol.ok else float("nan")
        out.append(dict(sex=sex, day=day, weight_kg=weight, milk_g=pi.milk_intake(day), milk_phe_mmol=milk_phe,
                        case=case, phe_lb=lp.col_lb[p], phe_ub=lp.col_ub[p], status=sol.status,
                        whole=float(sol.x[w]) if sol.ok else float("nan"), phe_uptake_mmol=-phe,
                        phe_mg_per_kg=-phe * PHE_MG_PER_MMOL / weight, seconds=round(sol.seconds, 1)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sex", default="female,male")
    ap.add_argument("--days", default="1,2,10,30,90,180")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    jobs = [(s, int(d)) for s in args.sex.split(",") for d in args.days.split(",")]
    rows = []
    t0 = time.time()
    with ProcessPoolExecutor(args.workers) as ex:
        for fut in as_completed([ex.submit(run, s, d) for s, d in jobs]):
            for r in fut.result():
                rows.append(r)
                print(" ".join(f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()),
                      flush=True)
    rows.sort(key=lambda r: (r["sex"], r["day"], r["case"]))
    out = results_dir() / "p1" / "phe_economy.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    print(f"wrote {out} in {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
