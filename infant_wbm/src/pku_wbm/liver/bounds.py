"""Bounds of one person in one condition: the adult liver after an overnight fast, in mmol per gram dry liver per hour.

`config/liver_fasting_bounds.csv` keeps every number in the unit of its source; this module converts, closes what the
liver does not express, closes the fluxes that the balances block, moves the measured means to the nearest feasible
values and leaves a narrow window around them. Bodies that are compared (one person, healthy and with PKU) look for those
values together, so that a measurement that both share has the same window in both.
"""

from __future__ import annotations

import ast
import functools
from dataclasses import dataclass
from typing import Any, Iterable, Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..campaign_io import Network
from ..paths import CONFIG_DIR, raw_dir
from . import linalg
from .model import STAGES, TAG_PER_VLDL

BOUNDS = CONFIG_DIR / "liver_fasting_bounds.csv"
CONDITIONS = {"healthy": ("all", "healthy"), "mild": ("all", "mild"), "pku": ("all", "pku"),
              "altpku": ("all", "pku", "altpku"), "tyrpku": ("all", "pku", "tyrpku"),
              "ceiling": ("ceiling",)}  # rows of the table that apply, the later ones win

BODY_KG = 70.0
DRY_SHARE = 0.27  # 1 - 0.734 of water (PMC2661039)
LIVER_GDW = 1500.0 * DRY_SHARE  # wet liver: men 1561 g PMID 22182984, women 1288 g PMID 26108038
BLOOD_FLOW = 1.5  # L/min, splanchnic 0.66-1.33 PMID 16373281, 1.1 PMID 34330201, rounded up
PER_LIVER = 60.0 / LIVER_GDW  # mmol/min per liver -> mmol/gDW/h
UNITS = {
    "mmol/gDW/h": 1.0,
    "mmol/min": PER_LIVER,
    "umol/min": PER_LIVER / 1000,
    "umol/kg/min": 60 * BODY_KG / LIVER_GDW / 1000,
    "umol/kg/h": BODY_KG / LIVER_GDW / 1000,
    "umol/g wet/min": 0.06 / DRY_SHARE,
    "mmol TAG/min": PER_LIVER / TAG_PER_VLDL,
    "g/day": 1000 / 24 / LIVER_GDW,  # divided by the molar mass
    "plasma uM, all of flow": BLOOD_FLOW / 1000 * PER_LIVER,
    "plasma uM, 25 % of flow": 0.25 * BLOOD_FLOW / 1000 * PER_LIVER,
}

NTPM_CUT = 1.0
ISOFORM_RULES = ("MAR06916", "MAR06914")  # ATP synthase, cytochrome oxidase: their rules ask for isoforms liver lacks
CAP = 1000.0
REACH = 2.0  # a virtual person stays within 2 sd of every mean


# ---------------------------------------------------------------- the table

def read_bounds(condition: str, stage: str = STAGES[-1]) -> pd.DataFrame:
    """Rows of the table for a condition, indexed by reaction, with min, max, mean, sd as fluxes in mmol/gDW/h.

    Uptake through an exchange is negative there. An empty min or max keeps the bound of the model in a reaction, and
    closes that side of an exchange (`table_bounds`).
    """
    table = pd.read_csv(BOUNDS)
    order = CONDITIONS[condition]
    table = table[table["condition"].isin(order) & (table["since"].map(STAGES.index) <= STAGES.index(stage))]
    rank = 10 * table["condition"].map(order.index) + table["since"].map(STAGES.index)
    table = table.iloc[np.argsort(rank.to_numpy(), kind="stable")].drop_duplicates("reaction", keep="last").sort_index()
    if unknown := set(table["unit"]) - set(UNITS):
        raise ValueError(f"unknown units {sorted(unknown)}")
    mass = table["molar_mass"].where(table["unit"] == "g/day", 1.0).to_numpy(dtype=float)
    factor = table["unit"].map(UNITS).to_numpy() / mass
    low, high, mean, sd = (table[c].to_numpy(dtype=float) * factor for c in ("min", "max", "mean", "sd"))
    uptake = (table["positive"] == "uptake").to_numpy()
    out = table.assign(min=np.where(uptake, -high, low) + 0.0, max=np.where(uptake, -low, high) + 0.0,
                       mean=np.where(uptake, -mean, mean), sd=sd)
    if np.isnan(factor).any():
        raise ValueError(f"no molar mass for {out.loc[np.isnan(factor), 'reaction'].tolist()}")
    return out.set_index("reaction")


def table_bounds(network: Network, table: pd.DataFrame, cap: float = CAP) -> tuple[np.ndarray, np.ndarray]:
    """Bounds of the network with the table on top: every exchange that the table does not name is closed."""
    reactions = network.reactions
    exchange = reactions["exchange"].to_numpy()
    lb = np.where(exchange, 0.0, np.clip(reactions["lb"].to_numpy(), -cap, cap))
    ub = np.where(exchange, 0.0, np.clip(reactions["ub"].to_numpy(), -cap, cap))
    for rid, low, high in zip(table.index, table["min"], table["max"]):
        j = network.index[rid]
        lb[j] = lb[j] if np.isnan(low) else low
        ub[j] = ub[j] if np.isnan(high) else high
    return lb, ub


# ---------------------------------------------------------------- expression

@functools.lru_cache(maxsize=1)
def liver_expression() -> dict[str, float]:
    """Ensembl gene -> nTPM in liver, consensus of the Human Protein Atlas 26."""
    table = pd.read_csv(raw_dir() / "HPA_v26" / "rna_tissue_consensus.tsv.zip", sep="\t")
    table = table[table["Tissue"] == "liver"]
    return dict(zip(table["Gene"], table["nTPM"].astype(float)))


def rule_holds(rule: str, absent: set[str]) -> bool:
    """Whether a gene rule ("A and (B or C)") is true when the genes in `absent` are missing."""
    def value(node: ast.expr) -> bool:
        if isinstance(node, ast.Name):
            return node.id not in absent
        if isinstance(node, ast.BoolOp):
            return (any if isinstance(node.op, ast.Or) else all)(map(value, node.values))
        raise ValueError(f"not a gene rule: {rule}")
    return value(ast.parse(rule.strip(), mode="eval").body)


def close_unexpressed(network: Network, lb: np.ndarray, ub: np.ndarray, lost: Iterable[str] = ()) -> int:
    """Close, in place, the reactions whose rule is false without the genes below 1 nTPM in liver and without `lost`.

    Genes that the atlas does not list count as present. Returns how many open reactions were closed.
    """
    expression, lost, closed = liver_expression(), set(lost), 0
    for j, (rid, rule) in enumerate(zip(network.reactions["id"], network.reactions["gene_rule"])):
        if not rule or rid in ISOFORM_RULES:
            continue
        genes = set(rule.replace("(", " ").replace(")", " ").split()) - {"and", "or"}
        absent = {g for g in genes if g in lost or expression.get(g, np.inf) < NTPM_CUT}
        if absent and not rule_holds(rule, absent):
            closed += bool(lb[j] < ub[j])
            lb[j] = ub[j] = 0.0
    return closed


# ---------------------------------------------------------------- blocked fluxes, nearest feasible values

def close_blocked(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray) -> tuple[int, int]:
    """Close, in place, the reversible fluxes that the balances force to zero: (dimension, how many were closed)."""
    kept = np.flatnonzero(linalg.movable(S, lb, ub))
    dimension, moves = linalg.null_space(S[:, kept])
    blocked = kept[~moves]
    lb[blocked] = ub[blocked] = 0.0
    return dimension, len(blocked)


def nearest(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray, columns: np.ndarray, mean: np.ndarray,
            sd: np.ndarray) -> np.ndarray:
    """Feasible values of some fluxes with the least sum of |value - mean| / sd."""
    return nearest_together(S, [(lb, ub)], [(columns, mean, sd)])[0]


def nearest_together(S: sp.csc_matrix, limits: Sequence[tuple[np.ndarray, np.ndarray]],
                     targets: Sequence[tuple[np.ndarray, np.ndarray, np.ndarray]],
                     shared: Iterable[int] = ()) -> list[np.ndarray]:
    """The same for several bodies {S v = 0, lb <= v <= ub} at once: the values of each one.

    limits: (lb, ub) of each body. targets: its (columns, mean, sd). The columns in `shared` are in the targets of every
    body with the same mean and sd; they take one value in all the bodies, and count once in the sum.
    """
    B, _, scale = linalg.equilibrate(S)
    n, bodies, shared = S.shape[1], len(limits), set(shared)
    aims = [(b * n + j, scale[j] / s, m / s) for b, target in enumerate(targets) for j, m, s in zip(*target)
            if b == 0 or j not in shared]
    ties = [(b * n + j, j, scale[j] / s) for j, _, s in zip(*targets[0]) if j in shared for b in range(1, bodies)]
    m, total = len(aims), bodies * n
    at, weight, aim = (np.array(x) for x in zip(*aims))
    pick = sp.csc_matrix((weight, (np.arange(m), at)), shape=(m, total))
    rows = [[sp.block_diag([B] * bodies), None, None], [pick, sp.identity(m), -sp.identity(m)]]
    if ties:
        one, first, weight = (np.array(x) for x in zip(*ties))
        k = np.arange(len(ties))
        rows.append([sp.csc_matrix((np.r_[weight, -weight], (np.r_[k, k], np.r_[one, first])), shape=(len(k), total)),
                     None, None])
    target = np.r_[np.zeros(bodies * S.shape[0]), aim, np.zeros(len(ties))]
    low, up = (np.concatenate([limit[side] / scale for limit in limits]) for side in (0, 1))
    status, x = linalg.solve(sp.bmat(rows, format="csc"), np.r_[np.zeros(total), np.ones(2 * m)],
                             np.r_[low, np.zeros(2 * m)], np.r_[up, np.full(2 * m, 1e3)], target, target,
                             solver="ipm", time_limit=300.0)
    if status != "Optimal":
        raise ValueError(f"the bounds admit no flux: {status}")
    values = [(x[b * n:(b + 1) * n] * scale)[columns] for b, (columns, *_) in enumerate(targets)]
    for value, (columns, *_) in zip(values[1:], targets[1:]):  # the ties hold within the tolerance of the solver
        value[np.isin(columns, list(shared))] = values[0][np.isin(targets[0][0], list(shared))]
    return values


# ---------------------------------------------------------------- one person

def person_scores(person: int, stage: str = STAGES[-1]) -> dict[str, float]:
    """Standard scores of virtual person k: one normal draw per measured flux, in alphabetical order, cut at +-2 sd.

    The same person has the same scores in every condition.
    """
    names = sorted(set().union(*(_measured(read_bounds(c, stage)).index for c in ("healthy", "pku"))))
    rng = np.random.default_rng([person, 7])
    return {r: float(np.clip(rng.normal(), -REACH, REACH)) for r in names}


def without_measurement(table: pd.DataFrame, skip: Iterable[str], stage: str = STAGES[-1]) -> pd.DataFrame:
    """The table without what was measured of some fluxes: neither mean nor range.

    An uptake keeps the ceiling of the rows `ceiling`, all that the blood brings. The other fluxes keep only their
    direction and CAP, because nothing physical limits them but the balances.
    """
    skip = list(skip)
    if strange := set(skip) - set(_measured(table).index):
        raise ValueError(f"not measured: {sorted(strange)}")
    table, ceiling = table.copy(), read_bounds("ceiling", stage)
    for rid in skip:
        uptake = table.at[rid, "positive"] == "uptake"
        table.loc[rid, ["min", "max"]] = ceiling.loc[rid, ["min", "max"]].to_numpy(dtype=float) if uptake else (0.0, CAP)
        table.loc[rid, ["mean", "sd"]] = np.nan
    return table


def _measured(table: pd.DataFrame) -> pd.DataFrame:
    return table[table["mean"].notna()]


@dataclass(frozen=True)
class Body:
    """A person in a condition before the measurements narrow it: bounds, and what was measured (column, mean, sd, status, shared)."""

    lb: np.ndarray
    ub: np.ndarray
    target: pd.DataFrame
    info: dict[str, Any]


def person_body(network: Network, condition: str, person: int | None = None, genes: bool = True, skip: Iterable[str] = (),
                stage: str = STAGES[-1]) -> Body:
    """person None is the average person; k draws every measured flux with default_rng([k, 7]).
    skip: measured fluxes that keep only their physical ceiling. info: dimension, closed_by_genes, blocked."""
    table = without_measurement(read_bounds(condition, stage), skip, stage)
    lb, ub = table_bounds(network, table)
    closed_by_genes = close_unexpressed(network, lb, ub) if genes else 0
    dimension, blocked = close_blocked(network.S, lb, ub)
    target = _measured(table)
    mean = target["mean"].to_numpy(copy=True)
    if person is not None:
        scores = person_scores(person, stage)
        mean += target["sd"].to_numpy() * np.array([scores[r] for r in target.index])
    target = pd.DataFrame({"column": [network.index[r] for r in target.index], "mean": mean, "sd": target["sd"],
                           "status": target["status"], "shared": target["condition"] == "all"}, index=target.index)
    return Body(lb, ub, target, dict(dimension=dimension, closed_by_genes=closed_by_genes, blocked=blocked))


def centres(network: Network, bodies: Sequence[Body]) -> list[np.ndarray]:
    """Nearest feasible values of the measured fluxes of each body. What does not depend on the condition (rows `all` of
    the table) takes one value in all of them. Raises when the bodies have no such values."""
    targets = [tuple(body.target[c].to_numpy() for c in ("column", "mean", "sd")) for body in bodies]
    shared = set.intersection(*(set(body.target["column"][body.target["shared"]]) for body in bodies))
    return nearest_together(network.S, [(body.lb, body.ub) for body in bodies], targets, shared if len(bodies) > 1 else ())


def narrowed(body: Body, value: np.ndarray, window: float) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """(lb, ub, info) of a body with each measured flux within `window` sd of its value; info adds the table `inputs`."""
    lb, ub, target = body.lb.copy(), body.ub.copy(), body.target
    columns, mean, sd = (target[c].to_numpy() for c in ("column", "mean", "sd"))
    lb[columns] = np.maximum(lb[columns], value - window * sd)
    ub[columns] = np.minimum(ub[columns], value + window * sd)
    inputs = pd.DataFrame({"reaction": target.index, "mean": mean, "sd": sd, "value": value, "z": (value - mean) / sd,
                           "status": target["status"].to_numpy()})
    return lb, ub, dict(body.info, inputs=inputs)


def person_bounds(network: Network, condition: str, person: int | None = None, window: float = 0.1, genes: bool = True,
                  skip: Iterable[str] = (), stage: str = STAGES[-1]) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """(lb, ub, info) of one person in one condition, alone. See `person_body` and `narrowed`."""
    body = person_body(network, condition, person, genes, skip, stage)
    return narrowed(body, centres(network, [body])[0], window)
