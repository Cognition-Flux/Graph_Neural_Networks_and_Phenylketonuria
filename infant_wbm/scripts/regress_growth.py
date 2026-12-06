"""P1 growth regression against the authors' NB_runSimulation results (results/3_2_Results/*results180.mat).

For each day t the day model is rebuilt with the weight the authors' loop used on that day:
    W(1) = 3.2 kg (female) / 3.3 kg (male);  W(t) = results.weight(t-1) / 1000
(the male loop keeps weights unrounded, the female loop rounds f and W to 4 decimals). Then:

* check   the authors' flux vector v(t) must be feasible in the rebuilt model: bounds, mass balance |Sv| and the
          coupling rows C v (dsense) d. Reported as absolute violations (bounds also relative to max(1, |bound|)).
* solve   max v_Whole on the fully coupled LP; compared with the authors' v(t, Whole). For females the weight
          chain W(t+1) = round(W(t) * round(f, 4), 4) is recomputed from our f to find rounding knife-edges.

Usage:
    uv run python scripts/regress_growth.py female [--days 1-180] [--solve] [--workers 6] [--form rows]
Writes results/p1/growth_<sex>.tsv (one row per day).
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy.io as sio

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.build.day_model import create_newborn  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.lp.container import from_model  # noqa: E402
from pku_wbm.lp.solvers import solve  # noqa: E402
from pku_wbm.matlab_compat import mround  # noqa: E402
from pku_wbm.paths import raw_dir, results_dir  # noqa: E402

PAPER = raw_dir() / "infant-WBM-paper"
RESULTS = {"female": "female_growth_models/infantWBM_female_results180.mat",
           "male": "male_growth_models/infantWBM_male_results180.mat"}
BASE = {"female": "babyGirl.mat", "male": "babyBoy.mat"}
INITIAL_WEIGHT = {"male": 3.3, "female": 3.2}

_base = None


def authors(sex: str):
    r = sio.loadmat(PAPER / "results/3_2_Results" / RESULTS[sex], squeeze_me=True, struct_as_record=False)["results"]
    rxns = [str(x) for x in np.asarray(r.rxns).ravel()]
    return np.asarray(r.weight, float).ravel(), np.asarray(r.v, float), rxns


def matlab_names(rxns: list[str]) -> list[str]:
    """Reaction IDs as MATLAB has them (the loader suffixes duplicated IDs with __dup<k>)."""
    return [re.sub(r"__dup\d+$", "", r) for r in rxns]


def day_weight(sex: str, day: int, weights_g: np.ndarray) -> float:
    return INITIAL_WEIGHT[sex] if day == 1 else float(weights_g[day - 2]) / 1000


def violations(cb, v: np.ndarray) -> dict:
    lb_v = np.maximum(cb.lb - v, 0.0)
    ub_v = np.maximum(v - cb.ub, 0.0)
    rel = np.maximum(lb_v / np.maximum(1, np.abs(cb.lb)), ub_v / np.maximum(1, np.abs(cb.ub)))
    sv = cb.S @ v - cb.b
    cv = cb.C @ v
    c_lo = np.where(cb.dsense == "L", -np.inf, cb.d)
    c_hi = np.where(cb.dsense == "G", np.inf, cb.d)
    cviol = np.maximum(np.maximum(c_lo - cv, cv - c_hi), 0.0)
    worst_b = int(np.argmax(np.maximum(lb_v, ub_v)))
    return dict(bound_viol=float(max(lb_v.max(), ub_v.max())), bound_viol_rel=float(rel.max()),
                worst_bound_rxn=cb.rxns[worst_b], sv_max=float(np.abs(sv).max()),
                coupling_viol=float(cviol.max()), n_coupling_viol_1e5=int((cviol > 1e-5).sum()))


def _init(sex: str) -> None:
    global _base
    _base = load_mat_model(PAPER / "models" / BASE[sex])


def run_day(sex: str, day: int, weight: float, v: np.ndarray | None, rxns: list[str], do_solve: bool, form: str,
            time_limit: float) -> dict:
    t0 = time.time()
    dm = create_newborn(_base, sex, weight, day)
    cb = dm.mm.to_cbmodel(f"{sex}_day_{day}")
    w = cb.rxn("Whole_body_objective_rxn")
    row = dict(sex=sex, day=day, weight_kg=weight, build_s=round(time.time() - t0, 1))
    if v is not None:
        if rxns != matlab_names(cb.rxns):
            raise RuntimeError("reaction order differs from the authors' results")
        row.update(f_authors=float(v[w]), **violations(cb, v))
    if do_solve:
        lp = from_model(cb, coupling=form)
        lp.obj[:] = 0.0
        lp.obj[w] = 1.0
        lp.maximize = True
        sol = solve(lp, "highs", method="ipm", time_limit=time_limit)
        row.update(status=sol.status, f_ours=sol.objective, solve_s=round(sol.seconds, 1))
        if sol.ok and v is not None:
            row["f_diff"] = sol.objective - float(v[w])
            row["round4_same"] = mround(sol.objective, 4) == mround(float(v[w]), 4)
    return row


def parse_days(s: str) -> list[int]:
    out = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sex", choices=["female", "male"])
    ap.add_argument("--days", default="1-180")
    ap.add_argument("--solve", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--form", default="rows", choices=["rows", "lifted"])
    ap.add_argument("--time-limit", type=float, default=3600)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    weights_g, V, rxns = authors(args.sex)
    days = parse_days(args.days)
    out = Path(args.out or results_dir() / "p1" / f"growth_{args.sex}{'_solve' if args.solve else ''}.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(args.sex,)) as ex:
        futs = {ex.submit(run_day, args.sex, d, day_weight(args.sex, d, weights_g), V[d - 1], rxns, args.solve,
                          args.form, args.time_limit): d for d in days}
        for fut in as_completed(futs):
            r = fut.result()
            rows.append(r)
            print(" ".join(f"{k}={r[k]:.6g}" if isinstance(r[k], float) else f"{k}={r[k]}" for k in r), flush=True)
    rows.sort(key=lambda r: r["day"])
    if args.sex == "female" and args.solve:  # recompute the weight chain from our f
        for r in rows:
            if r.get("f_ours") is not None:
                nxt = mround(r["weight_kg"] * mround(r["f_ours"], 4), 4)
                r["next_weight_ours"] = nxt
                r["next_weight_authors"] = float(weights_g[r["day"] - 1]) / 1000
                r["weight_chain_same"] = abs(nxt - r["next_weight_authors"]) < 1e-9
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with out.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
