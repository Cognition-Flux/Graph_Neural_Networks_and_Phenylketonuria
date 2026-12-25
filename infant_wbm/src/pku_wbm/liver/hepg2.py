"""The HepG2 cell from its measured growth and exchanges.

Rates of HepG2 cells at 6 mM glucose with their 95 % intervals: SysBioChalmers/LiverCellMetabolismSimulation, MIT licence,
PNAS 2020, doi 10.1073/pnas.1919250117. The cell is the corrected Human-GEM without the additions of the liver.
Assumed, not measured: at most 0.5 mmol O2/gDW/h, at least 1 mmol ATP/gDW/h for maintenance, 3 % of PAH in PKU.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..campaign_io import Network
from ..paths import raw_dir
from . import linalg
from .bounds import close_blocked
from .model import ATP_HYDROLYSIS, exchange_column

BIOMASS, PAH = "MAR13082", "MAR08539"
O2_CAP, ATP_FLOOR = 0.5, 1.0
PAH_LEFT = 0.03
WINDOW = 0.02  # of the half-width of each 95 % interval
SMALL_UPTAKES = ("thiamin", "hypoxanthine", "folate", "biotin", "pantothenate", "choline", "inositol", "nicotinamide",
                 "pyridoxine", "riboflavin", "thymidine", "aquacob(III)alamin", "lipoic acid", "linoleate", "linolenate",
                 "retinoate", "alpha-tocopherol", "gamma-tocopherol")  # at most 0.01 mmol/gDW/h each
FREE_UPTAKES = ("H2O", "Pi", "sulfate", "Fe2+")  # at most 10


def cell(model: Network) -> Network:
    """The network `hepg2`: the corrected model as it is."""
    return replace(model, name="hepg2")


def read_rates(network: Network, glucose_mM: int = 6) -> pd.DataFrame:
    """Measured rates by reaction: best, low and high in mmol/gDW/h, growth in 1/h; uptake is negative."""
    path = (raw_dir() / "HepG2_exchange" / "a288315273" / "confidenceIntervalls" / "output" / "pooledData"
            / f"hepg2-{glucose_mM}.tsv")
    table = pd.read_csv(path, sep="\t")
    names = table["Met"].str.replace("[s]", "", regex=False)
    unit = np.where(names == "biomass", 1.0, 1e-3)
    ids = network.reactions["id"]
    reaction = [BIOMASS if n == "biomass" else ids.iat[exchange_column(network, n)] for n in names]
    return pd.DataFrame({"name": names.to_numpy(), "best": table["Flux"].to_numpy() * unit,
                         "low": table[["Lb", "Ub"]].min(axis=1).to_numpy() * unit,
                         "high": table[["Lb", "Ub"]].max(axis=1).to_numpy() * unit}, index=reaction)


def interval_bounds(network: Network, rates: pd.DataFrame, o2: float = O2_CAP) -> tuple[np.ndarray, np.ndarray]:
    """The measured 95 % intervals as bounds; every other uptake closed except a short list, secretion open."""
    exchange = np.flatnonzero(network.reactions["exchange"])
    if (network.S[:, exchange].data > 0).any():
        raise ValueError("an exchange reaction is written as an uptake")
    lb, ub = (network.reactions[b].to_numpy(copy=True) for b in ("lb", "ub"))
    lb[exchange] = 0.0
    for names, most in ((SMALL_UPTAKES, 0.01), (FREE_UPTAKES, 10.0), (("O2",), o2)):
        for name in names:
            lb[exchange_column(network, name)] = -most
    ub[exchange_column(network, "hydroxide")] = 0.0  # with water and H+ it would be a loop through the medium
    lb[network.index[ATP_HYDROLYSIS]] = ATP_FLOOR
    J = [network.index[r] for r in rates.index]
    lb[J], ub[J] = rates["low"], rates["high"]
    return lb, ub


def closest(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray, columns: np.ndarray, target: np.ndarray,
            width: np.ndarray) -> np.ndarray:
    """Feasible values of some fluxes: the least largest |value - target| / width, then the least sum of them."""
    B, _, scale = linalg.equilibrate(S)
    n, k = S.shape[1], len(columns)
    pick = sp.csc_matrix((scale[columns] / width, (np.arange(k), columns)), shape=(k, n))
    zero, aim, far = np.zeros(S.shape[0]), target / width, np.full(k, linalg.INF)

    def program(distance: sp.spmatrix, most: float) -> np.ndarray:
        q = distance.shape[1]
        A = sp.bmat([[B, None], [pick, -distance], [pick, distance]], format="csc")
        status, x = linalg.solve(A, np.r_[np.zeros(n), np.ones(q)], np.r_[lb / scale, np.zeros(q)],
                                 np.r_[ub / scale, np.full(q, most)], np.r_[zero, -far, aim], np.r_[zero, aim, far],
                                 solver="ipm", time_limit=200.0)
        if status != "Optimal":
            raise ValueError(f"the measured rates admit no flux: {status}")
        return x

    largest = float(program(sp.csc_matrix(np.ones((k, 1))), 1e3)[n])
    x = program(sp.identity(k, format="csc"), 1.001 * largest + 1e-6)
    return (x[:n] * scale)[columns]


def forced_range(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray, column: int) -> tuple[float, float]:
    """Least and largest value of one flux."""
    B, _, scale = linalg.equilibrate(S)
    ends = []
    for sign in (1.0, -1.0):
        cost = np.zeros(S.shape[1])
        cost[column] = sign
        status, x = linalg.solve(B, cost, lb / scale, ub / scale, 0.0, 0.0, solver="simplex",
                                 primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9, time_limit=200.0)
        if status != "Optimal":
            raise ArithmeticError(f"range of a flux: {status}")
        ends.append(float(x[column] * scale[column]))
    return ends[0], ends[1]


def cell_bounds(network: Network, condition: str) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """(lb, ub, info) of the healthy or PKU cell, like `bounds.person_bounds`. info adds pah_range of the healthy cell.

    Healthy: growth and the 23 exchanges within 2 % of their half-widths around the closest feasible rates; PAH is free
    and the data decide it. PKU: PAH at most 3 % of the middle of the range that those rates force in the healthy cell;
    phenylalanine keeps its measured interval, and tyrosine may be taken up as fast as phenylalanine, because without
    PAH the measured tyrosine interval has no solution.
    """
    rates = read_rates(network)
    wide_lb, wide_ub = interval_bounds(network, rates)
    J = np.array([network.index[r] for r in rates.index])
    best, half = rates["best"].to_numpy(), (rates["high"] - rates["low"]).to_numpy() / 2
    value = closest(network.S, wide_lb, wide_ub, J, best, half)
    lb, ub = wide_lb.copy(), wide_ub.copy()
    lb[J], ub[J] = np.maximum(wide_lb[J], value - WINDOW * half), np.minimum(wide_ub[J], value + WINDOW * half)
    sd = half / 1.96
    inputs = pd.DataFrame({"reaction": rates.index, "mean": best, "sd": sd, "value": value, "z": (value - best) / sd,
                           "status": "measured"})
    pah = network.index[PAH]
    pah_range = forced_range(network.S, lb, ub, pah)
    if condition == "pku":
        phe, tyr = (network.index[rates.index[rates["name"] == n][0]] for n in ("phenylalanine", "tyrosine"))
        lb[phe], ub[phe] = wide_lb[phe], wide_ub[phe]
        lb[tyr], ub[tyr] = wide_lb[phe], wide_ub[tyr]
        ub[pah] = PAH_LEFT * sum(pah_range) / 2
        held = ~inputs["reaction"].isin([network.reactions["id"].iat[j] for j in (phe, tyr)])
        cap = pd.DataFrame({"reaction": [PAH], "mean": ub[pah], "sd": np.nan, "value": ub[pah], "z": np.nan,
                            "status": "judgement"})
        inputs = pd.concat([inputs[held], cap], ignore_index=True)
    elif condition != "healthy":
        raise ValueError(f"no HepG2 cell for {condition}")
    dimension, blocked = close_blocked(network.S, lb, ub)
    return lb, ub, dict(dimension=dimension, closed_by_genes=0, blocked=blocked, inputs=inputs, pah_range=pah_range)
