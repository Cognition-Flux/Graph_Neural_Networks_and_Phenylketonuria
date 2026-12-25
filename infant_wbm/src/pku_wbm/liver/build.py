"""Freeze an instance: python -m pku_wbm.liver.build v0|v1|v2.

`v0` holds the average person in three conditions; `v1` every case of config/human_gem_campaign.yaml, each with its own
nearest values; `v2` the same and one more, where the cases that are compared share their values. The sampler reads the
frozen files, never this code or the tables.
"""

from __future__ import annotations

import argparse
import functools
import json
import time
from dataclasses import dataclass, field, replace
from typing import Any

import pandas as pd

from ..campaign_io import CASE_COLUMNS, INPUT_COLUMNS, Network, instance_dir, write_instance
from . import hepg2, linalg, parallel
from .bounds import centres, narrowed, person_body, read_bounds
from .model import STAGES, corrected, liver, load_model

MIN_ROOM = 1e-5  # below this the sampler refuses a body
PEOPLE = 20


@dataclass(frozen=True)
class Spec:
    """One case: its name, its network and what `person_body` receives. The cases with the same `centres` look for the
    values of their measured fluxes together."""

    case: str
    condition: str
    person: int | None = None
    network: str = "liver22"
    options: dict[str, Any] = field(default_factory=dict)
    centres: str = ""


def specs(version: str) -> list[Spec]:
    """The cases of an instance, in order. The cap of the budget_* cases is a parameter of their runs, not a bound."""
    average = [Spec(f"avg_{condition}", condition) for condition in ("healthy", "mild", "pku")]
    if version == "v0":
        return average
    pair = ("healthy", "pku")
    table = read_bounds("healthy", version)
    cases = [
        *average,
        *(Spec(f"p{k:02d}_{condition}", condition, person=k) for k in range(PEOPLE) for condition in pair),
        *(Spec(f"hepg2_{condition}", condition, network="hepg2") for condition in pair),
        *(Spec(f"budget_{condition}", condition) for condition in pair),
        *(Spec(f"nogenes_{condition}", condition, options={"genes": False}) for condition in pair),
        *(Spec(f"wide_{condition}", condition, options={"window": 0.5}) for condition in pair),
        Spec("altpku_pku", "pku", options={"rows": "altpku"}),
        *([Spec("tyrpku_pku", "pku", options={"rows": "tyrpku"})] if version != "v1" else []),
        Spec("gem211_healthy", "healthy", network="liver211"),
        *(Spec(f"loo_{rid}", "healthy", options={"skip": [rid]}) for rid in table.index[table["mean"].notna()]),
    ]
    if version == "v1":
        return cases
    alone = lambda s: s.network == "hepg2" or "skip" in s.options  # the shared values would tell a flux left out
    group = lambda s: f"p{s.person:02d}" if s.person is not None else "avg" if s.options.get("genes", True) else "nogenes"
    return [s if alone(s) else replace(s, centres=group(s)) for s in cases]


def networks(version: str) -> dict[str, Network]:
    """The networks of an instance, by name."""
    model = corrected(load_model("2.2.0"), version)
    nets = {"liver22": liver(model, version)}
    if version != "v0":
        nets["hepg2"] = hepg2.cell(model)
        nets["liver211"] = liver(corrected(load_model("2.1.1"), version), version)
    return nets


def _limits(nets: dict[str, Network], version: str, group: list[Spec]) -> list[tuple[Any, ...]]:
    """(lb, ub, info, options) of the cases of a group, which take their centres from one search in the first network."""
    first = group[0].network
    if first == "hepg2":
        found = [hepg2.cell_bounds(nets[first], spec.condition) for spec in group]
        return [(lb, ub, info, {"window": hepg2.WINDOW, "pah_range": info["pah_range"]}) for lb, ub, info in found]
    bodies: dict[tuple[str, str], dict[str, Any]] = {}  # by what the table and the options say, then by network
    done = []
    for spec in group:
        given = {k: v for k, v in spec.options.items() if k not in ("rows", "window")}
        key = (spec.options.get("rows", spec.condition), json.dumps(given, sort_keys=True))
        if spec.network not in bodies.setdefault(key, {}):
            bodies[key][spec.network] = person_body(nets[spec.network], key[0], spec.person, stage=version, **given)
        done.append((key, spec.network, {"window": 0.1, **spec.options}))
    values = dict(zip(bodies, centres(nets[first], [body[first] for body in bodies.values()])))
    return [(*narrowed(bodies[key][name], values[key], options["window"]), options) for key, name, options in done]


def _group(nets: dict[str, Network], version: str, group: list[Spec]) -> list[tuple[Any, ...]]:
    """(lb, ub, row of cases.parquet, rows of inputs.parquet) of each case of a group."""
    names, done = ", ".join(spec.case for spec in group), []
    try:
        for spec, (lb, ub, info, options) in zip(group, _limits(nets, version, group)):
            row = dict(case=spec.case, network=spec.network, condition=spec.condition,
                       person="avg" if spec.person is None else f"p{spec.person:02d}",
                       options=json.dumps(options, sort_keys=True), dimension=info["dimension"],
                       closed_by_genes=info["closed_by_genes"], blocked=info["blocked"],
                       room=linalg.room(nets[spec.network].S, lb, ub), centres=spec.centres or spec.case)
            done.append((lb, ub, row, info["inputs"].assign(case=spec.case)))
    except (ArithmeticError, ValueError) as error:
        raise type(error)(f"{names}: {error}") from error
    return done


def groups(version: str) -> list[list[Spec]]:
    """The cases of an instance, those that share their centres together."""
    found: dict[str, list[Spec]] = {}
    for spec in specs(version):
        found.setdefault(spec.centres or spec.case, []).append(spec)
    return list(found.values())


def build(version: str, processes: int = 3) -> tuple[dict, dict, pd.DataFrame, pd.DataFrame]:
    """Everything `write_instance` needs, in memory: networks, bounds, cases, inputs."""
    nets = networks(version)
    found = [case for group in parallel.run(functools.partial(_group, nets, version), groups(version), processes)
             for case in group]
    order = [spec.case for spec in specs(version)]
    done = sorted(found, key=lambda case: order.index(case[2]["case"]))
    cases = pd.DataFrame([row for _, _, row, _ in done])
    if len(tight := cases[cases["room"] < MIN_ROOM]):
        raise ValueError(f"bounds without room: {tight[['case', 'room']].to_dict('records')}")
    inputs = pd.concat([table for *_, table in done], ignore_index=True)[list(INPUT_COLUMNS)]
    bounds = {row["case"]: (lb, ub) for lb, ub, row, _ in done}
    return nets, bounds, cases[[*CASE_COLUMNS, "room", "centres"]], inputs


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
