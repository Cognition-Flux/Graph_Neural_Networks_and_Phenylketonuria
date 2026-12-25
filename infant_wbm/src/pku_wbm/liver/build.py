"""Freeze an instance: python -m pku_wbm.liver.build v0|v1.

`v0` holds the average person in three conditions. The sampler reads the frozen files, never this code or the tables.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from ..campaign_io import CASE_COLUMNS, INPUT_COLUMNS, Network, instance_dir, write_instance
from . import linalg
from .bounds import person_bounds
from .model import STAGES, corrected, liver, load_model

MIN_ROOM = 1e-5  # below this the sampler refuses a body


@dataclass(frozen=True)
class Spec:
    """One case: its name, its network and what `person_bounds` receives."""

    case: str
    condition: str
    person: int | None = None
    network: str = "liver22"
    options: dict[str, Any] = field(default_factory=dict)


def specs(version: str) -> list[Spec]:
    """The cases of an instance, in order."""
    return [Spec(f"avg_{condition}", condition) for condition in ("healthy", "mild", "pku")]


def networks(version: str) -> dict[str, Network]:
    """The networks of an instance, by name."""
    return {"liver22": liver(corrected(load_model("2.2.0"), version), version)}


_NETWORKS: dict[str, Network] = {}  # filled before the workers are forked


def _bounds(job: tuple[Spec, str]) -> tuple[Any, ...]:
    spec, version = job
    network = _NETWORKS[spec.network]
    options = {"window": 0.1, **spec.options}
    lb, ub, info = person_bounds(network, spec.condition, spec.person, stage=version, **options)
    room = linalg.room(network.S, lb, ub)
    row = dict(case=spec.case, network=spec.network, condition=spec.condition,
               person="avg" if spec.person is None else f"p{spec.person:02d}", options=json.dumps(options, sort_keys=True),
               dimension=info["dimension"], closed_by_genes=info["closed_by_genes"], blocked=info["blocked"], room=room)
    return lb, ub, row, info["inputs"].assign(case=spec.case)


def build(version: str, processes: int = 3) -> tuple[dict, dict, pd.DataFrame, pd.DataFrame]:
    """Everything `write_instance` needs, in memory: networks, bounds, cases, inputs."""
    _NETWORKS.clear()
    _NETWORKS.update(networks(version))
    jobs = [(spec, version) for spec in specs(version)]
    if processes > 1 and len(jobs) > 1:
        with mp.get_context("fork").Pool(min(processes, len(jobs))) as pool:
            done = pool.map(_bounds, jobs, chunksize=1)
    else:
        done = [_bounds(job) for job in jobs]
    cases = pd.DataFrame([row for _, _, row, _ in done])
    if len(tight := cases[cases["room"] < MIN_ROOM]):
        raise ValueError(f"bounds without room: {tight[['case', 'room']].to_dict('records')}")
    inputs = pd.concat([table for *_, table in done], ignore_index=True)[list(INPUT_COLUMNS)]
    bounds = {row["case"]: (lb, ub) for lb, ub, row, _ in done}
    return dict(_NETWORKS), bounds, cases[[*CASE_COLUMNS, "room"]], inputs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("version", choices=STAGES)
    parser.add_argument("--processes", type=int, default=3)
    parser.add_argument("--dry-run", action="store_true", help="build and report, write nothing")
    args = parser.parse_args()
    start = time.time()
    nets, bounds, cases, inputs = build(args.version, args.processes)
    print(cases.to_string(index=False))
    for name, net in nets.items():
        print(f"{name}: {net.S.shape[0]} x {net.S.shape[1]}, {len(net.corrections)} corrected bounds")
    if not args.dry_run:
        print(write_instance(args.version, nets, bounds, cases, inputs).relative_to(instance_dir(args.version).parents[2]))
    print(f"{time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
