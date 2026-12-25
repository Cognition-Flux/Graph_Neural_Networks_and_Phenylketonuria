"""Linear programs and exact linear algebra behind the liver bounds: scaling, HiGHS, null space modulo a prime."""

from __future__ import annotations

import functools
from fractions import Fraction

import highspy
import numpy as np
import scipy.sparse as sp

PRIME = 2147483629
INF = 1e30


def equilibrate(A: sp.spmatrix, rounds: int = 30) -> tuple[sp.csc_matrix, np.ndarray, np.ndarray]:
    """(B, r, c) with B = diag(r) A diag(c): geometric-mean scaling of the nonzeros, then largest entry 1."""
    B = sp.csc_matrix(A, dtype=float).copy()
    B.sum_duplicates()
    B.eliminate_zeros()
    r, c = np.ones(B.shape[0]), np.ones(B.shape[1])
    for k in range(rounds):
        by_row = _scale(sp.csr_matrix(B), k < 20)
        if k < 20:
            by_col = _scale(sp.csc_matrix(sp.diags(by_row) @ B), True)
        else:
            by_col = _scale(B, False)
        B = sp.csc_matrix(sp.diags(by_row) @ B @ sp.diags(by_col))
        r *= by_row
        c *= by_col
    return B, r, c


def _scale(B: sp.csr_matrix | sp.csc_matrix, geometric: bool) -> np.ndarray:
    """Factor of each row (CSR) or column (CSC): 1 / geometric mean, or 1 / sqrt(largest), of its absolute entries."""
    count = np.diff(B.indptr)
    line = np.repeat(np.arange(len(count)), count)
    size = np.abs(B.data)
    if geometric:
        return np.exp(-np.bincount(line, np.log(size), len(count)) / np.maximum(count, 1))
    top = np.zeros(len(count))
    np.maximum.at(top, line, size)
    return 1 / np.sqrt(np.where(top > 0, top, 1.0))


def solve(A: sp.spmatrix, cost, col_lb, col_ub, row_lb, row_ub, **options) -> tuple[str, np.ndarray]:
    """Minimise cost x subject to row_lb <= A x <= row_ub, col_lb <= x <= col_ub with HiGHS, one thread: (status, x)."""
    h = highspy.Highs()
    for key, value in {"output_flag": False, "threads": 1, **options}.items():
        h.setOptionValue(key, value)
    A = sp.csc_matrix(A)
    lp = highspy.HighsLp()
    lp.num_row_, lp.num_col_ = A.shape
    as_float = lambda x, n: np.broadcast_to(np.asarray(x, dtype=float), n).copy()
    lp.col_cost_ = as_float(cost, A.shape[1])
    lp.col_lower_, lp.col_upper_ = as_float(col_lb, A.shape[1]), as_float(col_ub, A.shape[1])
    lp.row_lower_, lp.row_upper_ = as_float(row_lb, A.shape[0]), as_float(row_ub, A.shape[0])
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    h.passModel(lp)
    h.run()
    return h.modelStatusToString(h.getModelStatus()), np.array(h.getSolution().col_value)


def movable(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray) -> np.ndarray:
    """Mask of the fluxes that the signs alone let move in {S v = 0, lb <= v <= ub}.

    One program on the cone of the signs (a bound at zero keeps its sign, every other bound is dropped): each one-way
    flux that can move reaches 1, the others stay at 0, whatever the units. Reversible fluxes stay in the mask; the
    balances may still block them, see `null_space`. Fluxes with equal bounds must be zero.
    """
    free = np.flatnonzero(lb < ub)
    if np.any(lb[lb == ub] != 0):
        raise ValueError("a flux fixed at a nonzero value does not fit in the cone of the signs")
    B, _, _ = equilibrate(S[:, free])
    low, up = lb[free] == 0, ub[free] == 0
    one_way = np.flatnonzero(low | up)
    m, n = len(one_way), len(free)
    sign = sp.csc_matrix((np.where(low[one_way], 1.0, -1.0), (np.arange(m), one_way)), shape=(m, n))
    A = sp.bmat([[B, None], [sign, -sp.identity(m)]], format="csc")
    for crossover in ("off", "on"):
        status, x = solve(A, np.r_[np.zeros(n), -np.ones(m)], np.r_[np.where(low, 0.0, -INF), np.zeros(m)],
                          np.r_[np.where(up, 0.0, INF), np.ones(m)], 0.0, np.r_[np.zeros(B.shape[0]), np.full(m, INF)],
                          solver="ipm", run_crossover=crossover, time_limit=300.0)
        t = x[n:] if len(x) else np.zeros(m)
        if status == "Optimal" and not np.any((t > 1e-6) & (t < 0.99)):
            break
    else:
        raise ArithmeticError(f"the cone program did not decide which fluxes can move: {status}")
    mask = np.zeros(len(lb), dtype=bool)
    mask[free] = True
    mask[free[one_way[t <= 0.5]]] = False
    return mask


def room(S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray) -> float:
    """Largest relative slack that every nonzero bound can keep at once: positive when the body is full-dimensional in
    the fluxes that can move, negative when the bounds contradict one another. 1 is the middle of every interval."""
    kept = np.flatnonzero(movable(S, lb, ub))
    B, r, c = equilibrate(S[:, kept])
    low, up = lb[kept], ub[kept]
    L, U = np.flatnonzero(low != 0), np.flatnonzero(up != 0)
    half = 0.5 * (up - low)
    wl, wu = np.minimum(half[L], np.abs(low[L])), np.minimum(half[U], np.abs(up[U]))
    n = len(kept)
    at_least = sp.vstack([sp.csc_matrix((c[L] / wl, (np.arange(len(L)), L)), shape=(len(L), n)),
                          sp.csc_matrix((-c[U] / wu, (np.arange(len(U)), U)), shape=(len(U), n))])
    A = sp.bmat([[B, None], [at_least, -np.ones((len(L) + len(U), 1))]], format="csc")
    zero = np.zeros(S.shape[0])
    status, x = solve(A, np.r_[np.zeros(n), -1.0], np.r_[np.where(low == 0, 0.0, -INF), -INF],
                      np.r_[np.where(up == 0, 0.0, INF), 1.0], np.r_[zero, low[L] / wl, -up[U] / wu],
                      np.r_[zero, np.full(len(L) + len(U), INF)], solver="simplex", primal_feasibility_tolerance=1e-9,
                      dual_feasibility_tolerance=1e-9, time_limit=300.0)
    if status != "Optimal":
        raise ArithmeticError(f"the program for the common slack ended with: {status}")
    return float(x[-1])


def null_space(S: sp.csc_matrix, seed: int = 0) -> tuple[int, np.ndarray]:
    """(dimension of {S v = 0}, mask of the fluxes that are not zero in all of it), in exact arithmetic modulo a prime.

    Coefficients are read as the decimals written in the model file. The mask comes from two random members of the null
    space: a flux that can move is missed with probability about 1e-19.
    """
    C = sp.coo_matrix(S)
    values, which = np.unique(C.data, return_inverse=True)
    residues = np.array([_residue(v) for v in values], dtype=np.int64)
    keep = np.flatnonzero(np.bincount(C.row, minlength=C.shape[0]))
    place = np.full(C.shape[0], -1)
    place[keep[np.argsort(np.bincount(C.row, minlength=C.shape[0])[keep], kind="stable")]] = np.arange(len(keep))
    M = np.zeros((len(keep), C.shape[1]), dtype=np.int64)
    np.add.at(M, (place[C.row], C.col), residues[which])
    draws = np.random.default_rng(seed).integers(1, PRIME, (2, C.shape[1]))
    rank = _kernels()(M % PRIME, draws, PRIME)
    return C.shape[1] - rank, (draws != 0).any(0)


def _residue(value: float) -> int:
    f = Fraction(repr(float(value)))
    return f.numerator % PRIME * pow(f.denominator % PRIME, PRIME - 2, PRIME) % PRIME


@functools.lru_cache(maxsize=1)
def _kernels():
    import numba

    @numba.njit(cache=True)
    def eliminate(M, X, p):
        """Row echelon form of M modulo p; each row of X becomes a member of the null space. Returns the rank."""
        m, n = M.shape
        r = 0
        pivots = np.empty(min(m, n), np.int64)
        row = np.arange(m)
        for j in range(n):
            q, best = -1, n + 1
            for i in range(r, m):
                if M[row[i], j] != 0:
                    c = 0
                    for t in range(j, n):
                        c += M[row[i], t] != 0
                    if c < best:
                        q, best = i, c
            if q < 0:
                continue
            row[r], row[q] = row[q], row[r]
            top = M[row[r]]
            inverse, base, e = np.int64(1), top[j], p - 2
            while e > 0:
                if e & 1:
                    inverse = inverse * base % p
                base = base * base % p
                e >>= 1
            nz = np.flatnonzero(top)
            for t in nz:
                top[t] = top[t] * inverse % p
            for i in range(r + 1, m):
                line = M[row[i]]
                f = line[j]
                if f != 0:
                    for t in nz:
                        line[t] = (line[t] - f * top[t]) % p
            pivots[r] = j
            r += 1
            if r == m:
                break
        for k in range(X.shape[0]):
            for a in range(r - 1, -1, -1):
                top, j, s = M[row[a]], pivots[a], np.int64(0)
                for t in range(j + 1, n):
                    if top[t] != 0:
                        s = (s + top[t] * X[k, t]) % p
                X[k, j] = (p - s) % p
        return r

    return eliminate
