"""Which reactions can turn in a circle, and the least equivalent flux of every draw.

A uniform draw lets internal loops run up to the placeholder limits of the model. `remove_loops` keeps every exchange and every
reaction outside loops as drawn, and gives the others the least total flux that balances the same metabolites. The result is a
function of the loop-free fluxes alone; it is no longer a uniform sample of the loop reactions.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import highspy
import numba as nb
import numpy as np
import scipy.sparse as sp

from .polytope import Refused, SinglePoint, eliminate, equilibrate, exact_rank, find_interior, highs_lp, new_highs, _rref, _tidy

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


@nb.njit(cache=True)
def _orthonormal(X):
    "The columns of X made orthonormal in place, one after another, each one twice. Plain loops: BLAS would tie the last bits to its threads."
    m, k = X.shape
    for j in range(k):
        for _ in range(2):
            for q in range(j):
                dot = 0.0
                for i in range(m):
                    dot += X[i, q] * X[i, j]
                if dot != 0:
                    for i in range(m):
                        X[i, j] -= dot * X[i, q]
        size = 0.0
        for i in range(m):
            size += X[i, j] ** 2
        X[:, j] /= np.sqrt(size)


def conserved(A) -> sp.csr_matrix:
    """What no flux through the columns of A can change: an orthonormal basis of {y : y A = 0}, rows x dimension. In a network these are
    the conserved moieties of the loop reactions. The rank is checked in exact arithmetic."""
    B, _, scale = equilibrate(_tidy(A).T)
    M = B.toarray()
    m = M.shape[1]
    rank, pivot = _rref(M, np.arange(m), 1e-9)
    if rank != (exact := exact_rank(A)):
        raise Refused(f"the floating point rank of the loop reactions is {rank}, the exact one {exact}")
    pivot = pivot[:rank]
    others = np.setdiff1d(np.arange(m), pivot)
    X = np.zeros((m, len(others)))
    X[others, np.arange(len(others))] = 1.0
    X[pivot] = -M[:rank][:, others]
    X *= scale[:, None]
    _orthonormal(X)
    return sp.csr_matrix(X)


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


def remove_loops(S, lb, ub, v, reactions, threads: int = 3) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The loop `reactions` of v (reactions x draws) remade: len(reactions) x draws, which draws were solved, and for each draw how far
    the balance to meet was moved (largest metabolite, mmol/gDW/h). The other rows of v stay valid as they are. The draws go in 64
    fixed blocks, each with its own solver, so the answer does not depend on `threads`. Values below 1e-9 are exact zeros."""
    J = np.asarray(reactions, dtype=np.int64)
    draws = v.shape[1]
    if not len(J):
        return np.zeros((0, draws)), np.ones(draws, dtype=bool), np.zeros(draws)
    S = _tidy(S)
    rest = np.setdiff1d(np.arange(S.shape[1]), J)
    Sj = sp.csr_matrix(S[:, J])
    used = np.flatnonzero(np.diff(Sj.indptr) > 0)
    Sj, others = Sj[used], sp.csr_matrix(S[:, rest])[used]
    # what the loop reactions must balance, from the loop-free fluxes: from the loop fluxes themselves, a thousand times larger, it
    # would carry their rounding and the programs would be infeasible
    b = -(others @ v[rest])
    # the draws are balanced to about 1e-12, not exactly, and the solver gathers the error of a whole moiety in one metabolite, where it
    # can pass the tolerance. Only this part, which no loop flux can balance, is taken away; a draw that is truly unbalanced shows in `moved`
    Q = conserved(Sj)
    off = Q @ (Q.T @ b)
    b -= off
    moved = np.abs(off).max(0, initial=0.0)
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
    return np.clip(out, l[:, None], u[:, None], out=out), solved, moved
