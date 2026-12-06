"""P1 day-model regression: rebuild each day model with the port and compare it with the authors' published one.

The published models (Dataverse SGQUEH female, ECAJUW male) store the body weight they were built with
(IndividualParameters.bodyWeight). For each day the model is rebuilt from babyGirl/babyBoy with that weight and
compared: lb and ub (relative difference > 1e-9, with |b| < 1 compared absolutely), S (entries differing > 1e-12) and
the coupling constraints C, d, dsense.

Usage:
    uv run python scripts/regress_daymodels.py female [--days 1-180] > results/p1/regression_female_daymodels.tsv
Prints one TSV line per day.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.build.day_model import create_newborn  # noqa: E402
from pku_wbm.io.matlab import load_mat_model  # noqa: E402
from pku_wbm.paths import raw_dir  # noqa: E402

DATAVERSE = {"female": "SGQUEH_female_infant_WBMs", "male": "ECAJUW_male_infant_WBMs"}
BASE = {"female": "babyGirl.mat", "male": "babyBoy.mat"}
COLUMNS = ["sex", "day", "weight", "n_lb_mismatch", "n_ub_mismatch", "max_rel_diff", "S_diff_nnz", "C_same",
           "first_mismatches"]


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
    args = ap.parse_args()
    base = load_mat_model(raw_dir() / "infant-WBM-paper/models" / BASE[args.sex])
    print("\t".join(COLUMNS), flush=True)
    for day in parse_days(args.days):
        p = raw_dir() / "dataverse" / DATAVERSE[args.sex] / f"{args.sex}_day_{day}.mat"
        if not p.exists():
            print(f"{args.sex}\t{day}\tNA\tmissing", flush=True)
            continue
        ref = load_mat_model(p)
        w = float(ref.fields["IndividualParameters"].bodyWeight)
        mm = create_newborn(base, args.sex, w, day).mm
        if ref.rxns != base.rxns:
            raise RuntimeError(f"day {day}: reaction list differs from the base model")
        rel = lambda a, b: np.abs(a - b) / np.maximum(1, np.abs(b))  # noqa: E731
        bl = np.flatnonzero((rel(mm.lb, ref.lb) > 1e-9) | (np.isnan(mm.lb) != np.isnan(ref.lb)))
        bu = np.flatnonzero((rel(mm.ub, ref.ub) > 1e-9) | (np.isnan(mm.ub) != np.isnan(ref.ub)))
        mx = max(np.nanmax(rel(mm.lb, ref.lb)), np.nanmax(rel(mm.ub, ref.ub)))
        sd = (abs(ref.S - mm.S) > 1e-12).nnz
        c_same = ((abs(ref.C - base.C) > 0).nnz == 0 and np.array_equal(ref.d, base.d)
                  and np.array_equal(ref.dsense, base.dsense))
        ex = ";".join(f"{ref.rxns[i]}:lb {mm.lb[i]:.6g}/{ref.lb[i]:.6g}" for i in bl[:3]) + ";" + ";".join(
            f"{ref.rxns[i]}:ub {mm.ub[i]:.6g}/{ref.ub[i]:.6g}" for i in bu[:3])
        print(f"{args.sex}\t{day}\t{w}\t{len(bl)}\t{len(bu)}\t{mx:.3g}\t{sd}\t{c_same}\t{ex}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
