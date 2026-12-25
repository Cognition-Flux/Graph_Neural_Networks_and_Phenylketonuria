"""Which reactions can turn in a circle, and the least equivalent flux of every draw.

A uniform draw lets internal loops run up to the placeholder limits of the model. `remove_loops` keeps every exchange and every
reaction outside loops as drawn, and gives the others the least total flux that balances the same metabolites. The result is a
function of the loop-free fluxes alone; it is no longer a uniform sample of the loop reactions.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import highspy
import numpy as np
import scipy.sparse as sp

from .polytope import SinglePoint, eliminate, find_interior, highs_lp, new_highs, _tidy

BLOCKS = 64             # fixed: the solver starts from its previous answer, so the split of the draws must not depend on threads
ZERO = 1e-9             # below this a remade flux is solver noise; noise once gave a false alarm of convergence
UNIT = 1000.0           # the programs are solved in umol, so that the tolerance of 1e-9 of the solver is 1e-12 mmol


def loop_space(S, lb, ub, exchange) -> tuple[np.ndarray, int]:
    "Positions of the reactions that can carry flux with every exchange shut, and the dimension of that set."
    S = _tidy(S)
    exchange = np.asarray(exchange)
    shut = exchange if exchange.dtype == bool else np.isin(np.arange(S.shape[1]), exchange)
    # only the signs matter: any flux of a closed network can be scaled down until it fits its bounds
    l, u = np.where((lb < 0) & ~shut, -1.0, 0.0), np.where((ub > 0) & ~shut, 1.0, 0.0)
    try:
        inner = find_interior(S, l, u)
        if not len(inner.kept):
            return np.zeros(0, dtype=np.int64), 0
        basis = eliminate(S, inner, inner.v, np.arange(S.shape[1]))
    except SinglePoint:
        return np.zeros(0, dtype=np.int64), 0
    return inner.kept[basis.moves], basis.dimension


def loop_reactions(S, lb, ub, exchange) -> np.ndarray:
    "Positions of the reactions that can carry flux with every exchange shut."
    return loop_space(S, lb, ub, exchange)[0]


class _LeastFlux:
    "min sum weight |w| with S_J w = b and the bounds of the model, warm from one draw to the next."

    def __init__(self, Sj: sp.csr_matrix, lb: np.ndarray, ub: np.ndarray, weight: np.ndarray):
        self.n = Sj.shape[1]
        rows = Sj.shape[0]
        forward, backward = (np.maximum(lb, 0), np.maximum(ub, 0)), (np.maximum(-ub, 0), np.maximum(-lb, 0))
        self.h = new_highs(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9)
        self.h.passModel(highs_lp(sp.hstack([Sj, -Sj]), np.r_[weight, weight], UNIT * np.r_[forward[0], backward[0]],
                                  UNIT * np.r_[forward[1], backward[1]], np.zeros(rows), np.zeros(rows)))
        self.rows = np.arange(rows, dtype=np.int32)

    def __call__(self, b: np.ndarray) -> tuple[np.ndarray, bool]:
        self.h.changeRowsBounds(len(b), self.rows, UNIT * b, UNIT * b)
        self.h.run()
        w = np.array(self.h.getSolution().col_value) / UNIT
        return w[:self.n] - w[self.n:], self.h.getModelStatus() == highspy.HighsModelStatus.kOptimal


def remove_loops(S, lb, ub, v, reactions, threads: int = 3) -> tuple[np.ndarray, np.ndarray]:
    """The loop `reactions` of v (reactions x draws) remade: len(reactions) x draws, and which draws were solved. The other rows of v
    stay valid as they are. The draws go in 64 fixed blocks, each with its own solver, so the answer does not depend on `threads`.
    Values below 1e-9 are exact zeros."""
    J = np.asarray(reactions, dtype=np.int64)
    draws = v.shape[1]
    if not len(J):
        return np.zeros((0, draws)), np.ones(draws, dtype=bool)
    S = sp.csc_matrix(S)
    rest = np.setdiff1d(np.arange(S.shape[1]), J)
    Sj = sp.csr_matrix(S[:, J])
    used = np.flatnonzero(np.diff(Sj.indptr) > 0)
    Sj, others = Sj[used], sp.csr_matrix(S[:, rest])[used]
    # what the loop reactions must balance, from the loop-free fluxes: from the loop fluxes themselves, a thousand times larger, it
    # would carry their rounding and the programs would be infeasible
    b = -(others @ v[rest])
    l, u = np.asarray(lb, dtype=float)[J], np.asarray(ub, dtype=float)[J]
    weight = 1 + 0.01 * np.random.default_rng(11).random(len(J))     # no ties: with equal weights the least flux is not unique
    out, solved = np.empty((len(J), draws)), np.zeros(draws, dtype=bool)

    def block(at):
        if not len(at):
            return
        solve = _LeastFlux(Sj, l, u, weight)
        for q in at:
            out[:, q], solved[q] = solve(b[:, q])

    with ThreadPoolExecutor(threads) as pool:
        list(pool.map(block, np.array_split(np.arange(draws), BLOCKS)))
    out[(np.abs(out) < ZERO) & ((l <= 0) & (u >= 0))[:, None]] = 0.0
    return np.clip(out, l[:, None], u[:, None], out=out), solved
