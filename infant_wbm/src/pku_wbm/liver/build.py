"""Freeze an instance: python -m pku_wbm.liver.build v0|v1.

`v0` holds the average person in three conditions; `v1` every case of config/human_gem_campaign.yaml. The sampler reads
the frozen files, never this code or the tables.
"""

from __future__ import annotations

import argparse
import functools
import json
import time
from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from ..campaign_io import CASE_COLUMNS, INPUT_COLUMNS, Network, instance_dir, write_instance
from . import hepg2, linalg, parallel
from .bounds import person_bounds, read_bounds
from .model import STAGES, corrected, liver, load_model

MIN_ROOM = 1e-5  # below this the sampler refuses a body
PEOPLE = 20


@dataclass(frozen=True)
class Spec:
    """One case: its name, its network and what `person_bounds` receives."""

    case: str
    condition: str
    person: int | None = None
    network: str = "liver22"
    options: dict[str, Any] = field(default_factory=dict)


def specs(version: str) -> list[Spec]:
    """The cases of an instance, in order. The cap of the budget_* cases is a parameter of their runs, not a bound."""
    average = [Spec(f"avg_{condition}", condition) for condition in ("healthy", "mild", "pku")]
    if version == "v0":
        return average
    pair = ("healthy", "pku")
    table = read_bounds("healthy", version)
    return [
        *average,
        *(Spec(f"p{k:02d}_{condition}", condition, person=k) for k in range(PEOPLE) for condition in pair),
        *(Spec(f"hepg2_{condition}", condition, network="hepg2") for condition in pair),
        *(Spec(f"budget_{condition}", condition) for condition in pair),
        *(Spec(f"nogenes_{condition}", condition, options={"genes": False}) for condition in pair),
        *(Spec(f"wide_{condition}", condition, options={"window": 0.5}) for condition in pair),
        Spec("altpku_pku", "pku", options={"rows": "altpku"}),
        Spec("gem211_healthy", "healthy", network="liver211"),
        *(Spec(f"loo_{rid}", "healthy", options={"skip": [rid]}) for rid in table.index[table["mean"].notna()]),
    ]


def networks(version: str) -> dict[str, Network]:
    """The networks of an instance, by name."""
    model = corrected(load_model("2.2.0"), version)
    nets = {"liver22": liver(model, version)}
    if version != "v0":
        nets["hepg2"] = hepg2.cell(model)
        nets["liver211"] = liver(corrected(load_model("2.1.1"), version), version)
    return nets


def _bounds(nets: dict[str, Network], version: str, spec: Spec) -> tuple[Any, ...]:
    network = nets[spec.network]
    if spec.network == "hepg2":
        options = {"window": hepg2.WINDOW}
        lb, ub, info = hepg2.cell_bounds(network, spec.condition)
        options["pah_range"] = info["pah_range"]
    else:
        options = {"window": 0.1, **spec.options}
        given = {k: v for k, v in options.items() if k != "rows"}
        lb, ub, info = person_bounds(network, options.get("rows", spec.condition), spec.person, stage=version, **given)
    room = linalg.room(network.S, lb, ub)
    row = dict(case=spec.case, network=spec.network, condition=spec.condition,
               person="avg" if spec.person is None else f"p{spec.person:02d}", options=json.dumps(options, sort_keys=True),
               dimension=info["dimension"], closed_by_genes=info["closed_by_genes"], blocked=info["blocked"], room=room)
    return lb, ub, row, info["inputs"].assign(case=spec.case)


def _case(nets: dict[str, Network], version: str, spec: Spec) -> tuple[Any, ...]:
    try:
        return _bounds(nets, version, spec)
    except (ArithmeticError, ValueError) as error:
        raise type(error)(f"case {spec.case}: {error}") from error


def build(version: str, processes: int = 3) -> tuple[dict, dict, pd.DataFrame, pd.DataFrame]:
    """Everything `write_instance` needs, in memory: networks, bounds, cases, inputs."""
    nets = networks(version)
    done = parallel.run(functools.partial(_case, nets, version), specs(version), processes)
    cases = pd.DataFrame([row for _, _, row, _ in done])
    if len(tight := cases[cases["room"] < MIN_ROOM]):
        raise ValueError(f"bounds without room: {tight[['case', 'room']].to_dict('records')}")
    inputs = pd.concat([table for *_, table in done], ignore_index=True)[list(INPUT_COLUMNS)]
    bounds = {row["case"]: (lb, ub) for lb, ub, row, _ in done}
    return nets, bounds, cases[[*CASE_COLUMNS, "room"]], inputs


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
