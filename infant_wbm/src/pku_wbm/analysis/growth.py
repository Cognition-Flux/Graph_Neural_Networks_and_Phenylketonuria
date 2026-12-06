"""Daily growth simulation: NB_runSimulation (infant-WBM-paper), ported.

Each day t: build the day model for the current weight, maximise v_Whole (the daily growth factor f) on the fully
coupled LP, then grow: male W ← W·f (unrounded); female f ← round(f, 4), W ← round(W·f, 4). The authors store the
next day's weight in grams.

`max_growth` is the one-day LP. With `guess` (e.g. the previous day's f) it uses the trust-region method of
`lp.lazy.solve_growth`, which is exact by LP convexity; without it, the plain coupled LP.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from ..build.day_model import create_newborn
from ..io.matlab import CbModel
from ..lp.container import from_model
from ..lp.lazy import solve_growth
from ..lp.solvers import Solution, solve
from ..matlab_compat import mround

INITIAL_WEIGHT = {"male": 3.3, "female": 3.2}
WHOLE = "Whole_body_objective_rxn"


def max_growth(cb: CbModel, solver: str = "highs", guess: float | None = None, form: str = "rows",
               **opts) -> Solution:
    w = cb.rxn(WHOLE)
    if guess is not None:
        sol, _ = solve_growth(cb, WHOLE, float(cb.lb[w]), float(cb.ub[w]), guess=guess, solver=solver, **opts)
        return sol
    lp = from_model(cb, coupling=form)
    lp.obj[:] = 0.0
    lp.obj[w] = 1.0
    lp.maximize = True
    return solve(lp, solver, **opts)


@dataclass
class GrowthRun:
    sex: str
    days: list[int] = field(default_factory=list)
    weight_used_kg: list[float] = field(default_factory=list)   # the weight each day's model was built with
    growth: list[float] = field(default_factory=list)           # f as used (female: rounded to 4 decimals)
    growth_raw: list[float] = field(default_factory=list)       # the LP optimum
    weight_g: list[float] = field(default_factory=list)         # weight after the day's growth, grams (authors' format)
    status: list[str] = field(default_factory=list)
    seconds: list[float] = field(default_factory=list)
    fluxes: list[np.ndarray] = field(default_factory=list)


def run_growth(base: CbModel, sex: str, start: int = 1, end: int = 180, weight: float | None = None,
               solver: str = "highs", use_guess: bool = True, keep_fluxes: bool = False,
               log: Callable | None = print, **opts) -> GrowthRun:
    """NB_runSimulation from `start` to `end`. `weight` (kg) defaults to the initial weight on day 1; other start days
    need it (the authors read round(reference_weight(start-1)/1000, 4))."""
    if weight is None:
        if start != 1:
            raise ValueError("give the start weight for start > 1")
        weight = INITIAL_WEIGHT[sex]
    run = GrowthRun(sex=sex)
    guess = None
    for day in range(start, end + 1):
        t0 = time.time()
        cb = create_newborn(base, sex, weight, day).mm.to_cbmodel(f"{sex}_day_{day}")
        sol = max_growth(cb, solver, guess if use_guess else None, **opts)
        run.days.append(day)
        run.weight_used_kg.append(weight)
        run.status.append(sol.status)
        run.seconds.append(time.time() - t0)
        if not sol.ok:  # the authors stop when the LP is infeasible (stat 0)
            if log:
                log(f"{sex} day {day}: {sol.status}; stopping")
            break
        f_raw = float(sol.objective)
        f = f_raw if sex == "male" else mround(f_raw, 4)
        weight = weight * f if sex == "male" else mround(weight * f, 4)
        run.growth_raw.append(f_raw)
        run.growth.append(f)
        run.weight_g.append(weight * 1000)
        if keep_fluxes:
            run.fluxes.append(sol.x[:cb.n_rxns].copy())
        guess = f_raw
        if log:
            log(f"{sex} day {day}: f = {f_raw:.10f} -> W = {weight * 1000:.4f} g ({run.seconds[-1]:.0f}s)")
    return run
