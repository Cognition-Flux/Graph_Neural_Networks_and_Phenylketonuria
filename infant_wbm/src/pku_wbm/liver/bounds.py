"""Bounds of one person in one condition: the adult liver after an overnight fast, in mmol per gram dry liver per hour.

`config/liver_fasting_bounds.csv` keeps every number in the unit of its source; this module converts, closes what the
liver does not express, closes the fluxes that the balances block, moves the measured means to the nearest feasible
values and leaves a narrow window around them.
"""

from __future__ import annotations

import ast
import functools
from typing import Any, Iterable

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..campaign_io import Network
from ..paths import CONFIG_DIR, raw_dir
from . import linalg
from .model import STAGES, TAG_PER_VLDL

BOUNDS = CONFIG_DIR / "liver_fasting_bounds.csv"
CONDITIONS = {"healthy": ("all", "healthy"), "mild": ("all", "mild"), "pku": ("all", "pku"),
              "altpku": ("all", "pku", "altpku"),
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

def read_bounds(condition: str, stage: str = "v1") -> pd.DataFrame:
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
    B, _, scale = linalg.equilibrate(S)
    n, m = S.shape[1], len(columns)
    pick = sp.csc_matrix((scale[columns] / sd, (np.arange(m), columns)), shape=(m, n))
    A = sp.bmat([[B, None, None], [pick, sp.identity(m), -sp.identity(m)]], format="csc")
    target = np.r_[np.zeros(S.shape[0]), mean / sd]
    status, x = linalg.solve(A, np.r_[np.zeros(n), np.ones(2 * m)], np.r_[lb / scale, np.zeros(2 * m)],
                             np.r_[ub / scale, np.full(2 * m, 1e3)], target, target, solver="ipm", time_limit=300.0)
    if status != "Optimal":
        raise ValueError(f"the bounds admit no flux: {status}")
    return (x[:n] * scale)[columns]


# ---------------------------------------------------------------- one person

def person_scores(person: int, stage: str = "v1") -> dict[str, float]:
    """Standard scores of virtual person k: one normal draw per measured flux, in alphabetical order, cut at +-2 sd.

    The same person has the same scores in every condition.
    """
    names = sorted(set().union(*(_measured(read_bounds(c, stage)).index for c in ("healthy", "pku"))))
    rng = np.random.default_rng([person, 7])
    return {r: float(np.clip(rng.normal(), -REACH, REACH)) for r in names}


def without_measurement(table: pd.DataFrame, skip: Iterable[str], stage: str = "v1") -> pd.DataFrame:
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


def person_bounds(network: Network, condition: str, person: int | None = None, window: float = 0.1, genes: bool = True,
                  skip: Iterable[str] = (), stage: str = "v1") -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """(lb, ub, info). person None is the average person; k draws every measured flux with default_rng([k, 7]).
    skip: measured fluxes that keep only their physical ceiling. info: dimension, closed_by_genes, blocked, inputs."""
    table = without_measurement(read_bounds(condition, stage), skip, stage)
    lb, ub = table_bounds(network, table)
    closed_by_genes = close_unexpressed(network, lb, ub) if genes else 0
    dimension, blocked = close_blocked(network.S, lb, ub)

    target = _measured(table)
    mean, sd = target["mean"].to_numpy(copy=True), target["sd"].to_numpy()
    if person is not None:
        scores = person_scores(person, stage)
        mean += sd * np.array([scores[r] for r in target.index])
    columns = np.array([network.index[r] for r in target.index])
    value = nearest(network.S, lb, ub, columns, mean, sd)
    lb[columns] = np.maximum(lb[columns], value - window * sd)
    ub[columns] = np.minimum(ub[columns], value + window * sd)
    inputs = pd.DataFrame({"reaction": target.index, "mean": mean, "sd": sd, "value": value, "z": (value - mean) / sd,
                           "status": target["status"].to_numpy()})
    return lb, ub, dict(dimension=dimension, closed_by_genes=closed_by_genes, blocked=blocked, inputs=inputs)
