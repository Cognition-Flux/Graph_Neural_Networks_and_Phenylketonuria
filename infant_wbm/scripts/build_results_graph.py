"""Build the results graph of the Human-GEM sampling, one part at a time.

    poc/.venv/bin/python scripts/build_results_graph.py --part core                     # the release, rebuilt with 0 differences
    poc/.venv/bin/python scripts/build_results_graph.py --part download                 # sources asked by identifier
    poc/.venv/bin/python scripts/build_results_graph.py --part thermo                   # reads the eQuilibrator data of .venv
    poc/.venv/bin/python scripts/build_results_graph.py --part describe
    poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance v1     # joins what is built and the finished runs
    poc/.venv/bin/python scripts/build_results_graph.py --part check --instance v1

The parts `compounds` and `proteins` are made in blocks of 100 by the campaign (python -m pku_wbm.campaign work --kind compounds).
Parts do not depend on the instance and stay in results_dir()/human_gem_sampling/v1/graph_parts; `bundle` marks as absent those
that are not finished. The graph goes to results_dir()/human_gem_sampling/<instance>/graph/.
"""

from __future__ import annotations

import argparse
import importlib
import json
import sys
import time
from pathlib import Path

from pku_wbm import campaign_io as io
from pku_wbm.graph import core as C


def parts_dir() -> Path:
    return io.base_dir() / "v1" / "graph_parts"


def say(text: str) -> None:
    print(f"{time.strftime('%H:%M:%S')} {text}", flush=True)


def core_part() -> int:
    sources = C.read_sources()
    report = C.lossless(C.build_core(sources), sources)
    for name, (size, wrong) in report.items():
        say(f"{name}: {size} compared, {wrong} differences")
    folder = parts_dir() / "core"
    folder.mkdir(parents=True, exist_ok=True)
    io.write_json(folder / "lossless.json", {k: dict(compared=v[0], differences=v[1]) for k, v in report.items()})
    return int(any(v[1] for v in report.values()))


def bundle_part(version: str, runs: list[str] | None, draws: int | None) -> int:
    from pku_wbm.graph import bundle as B, runs as R

    core = C.build_core(C.read_sources())
    layer = R.build_layer(core, version, runs, limit=draws)
    say(f"{len(layer.runs)} runs, {len(layer.excluded)} left out")
    parts = {}
    for name in B.PARTS:
        load = getattr(importlib.import_module(f"pku_wbm.graph.{name}"), "load_part", None)
        parts[name] = load(parts_dir() / name) if load else None
        say(f"{name}: {'present' if parts[name] else 'absent'}")
    tables = dict(history=C.curation_history(), metabolic_task=C.metabolic_tasks(core))
    built = B.assemble(core, layer, parts, R.tissue_expression(), tables)
    say("assembled")
    folder = B.write(built, layer, B.bundle_dir(version), log=say)
    say(f"written to {folder}")
    return check_part(version)


def check_part(version: str) -> int:
    from pku_wbm.graph import bundle as B

    folder = B.bundle_dir(version)
    report = B.check(B.ResultsGraph(folder))
    for name, (ok, note) in report.items():
        say(f"{'ok    ' if ok else 'ABSENT' if ok is None else 'WRONG '} {name}: {note}")
    io.write_json(folder.parent / "check.json", {k: dict(ok=v[0], note=v[1]) for k, v in report.items()})
    return int(any(ok is False for ok, _ in report.values()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["core", "download", "thermo", "describe", "bundle", "check"])
    ap.add_argument("--instance", default="v1")
    ap.add_argument("--runs", nargs="+", help="only these runs (default: every finished one)")
    ap.add_argument("--draws", type=int, help="only the first draws of each run")
    a = ap.parse_args()
    if a.part == "core":
        return core_part()
    if a.part == "bundle":
        return bundle_part(a.instance, a.runs, a.draws)
    if a.part == "check":
        return check_part(a.instance)
    importlib.import_module(f"pku_wbm.graph.{a.part}").build(parts_dir() / a.part, log=say)
    return 0


if __name__ == "__main__":
    sys.exit(main())
