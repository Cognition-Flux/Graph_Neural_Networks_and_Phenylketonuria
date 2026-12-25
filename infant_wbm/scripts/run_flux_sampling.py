"""Sample cases of a frozen instance, one after the other, with the same protection as the campaign.

    .venv/bin/python scripts/run_flux_sampling.py --instance v0 --runs avg_healthy_s1 avg_pku_s1
    .venv/bin/python scripts/run_flux_sampling.py --instance v1 --runs p07_pku_s1 --draws 2560 --out /some/folder

A run is <case>_s<seed>; any case of the instance and any seed will do. Runs go to results_dir()/human_gem_sampling/<instance>/runs/
unless --out is given. A run that does not pass every check leaves FAILED.json with the names of the checks, and no fluxes.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--draws", type=int)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--total-flux-cap", type=float, help="cap the total flux instead of removing loops, mmol/gDW/h")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):  # before numpy is imported
        os.environ[name] = str(a.threads)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from pku_wbm import campaign as C
    from pku_wbm import campaign_io as io

    cfg = C.load_config()
    listed = {u.id: u for u in C.units(cfg, "sampling", a.instance)}
    known, units = set(io.load_cases(a.instance)["case"]), []
    for run in a.runs:
        m = re.fullmatch(r"(.+)_s(\d+)", run)
        if not m or m[1] not in known:
            raise SystemExit(f"{run}: not <case>_s<seed> with a case of instance {a.instance}")
        params = dict(listed[run].params) if run in listed else dict(instance=a.instance, case=m[1], seed=int(m[2]), draws=cfg["sampling"]["draws"])
        if a.draws:
            params["draws"] = a.draws
        if a.total_flux_cap:
            params["total_flux_cap"] = a.total_flux_cap
        folder = (a.out / run) if a.out else io.run_dir(a.instance, run)
        units.append(C.Unit(run, "sampling", folder, params, listed[run].group if run in listed else "extra"))
    code = C.work_on(units, C.kinds(cfg)["sampling"], a.threads, log=lambda s: print(s, flush=True))
    return code or int(any((u.folder / "FAILED.json").exists() for u in units))


if __name__ == "__main__":
    sys.exit(main())
