"""Preparation of {v : S v = 0, lb <= v <= ub} for sampling, with an exact proof of its dimension.

Three steps, each of which refuses with the names of the reactions when it cannot give its guarantee:

1. `find_interior`: two linear programs. The first handles only the zero bounds, on a cone where units do not matter, and tells
   which fluxes can never leave zero. The second, small, finds a point where every other bound is slack.
2. `eliminate`: v = t0 + N z, with z the free fluxes. The elimination runs in floating point; a second one modulo a prime decides
   the rank, the zero pattern of N, the constant fluxes and the groups of proportional fluxes, so no tolerance enters.
3. `prove`: in rational arithmetic, a point with every kept bound strictly slack and a dual vector that forces the others to zero.
   Both together make the dimension and the list of always-zero fluxes a theorem.

Coefficients and bounds are read as the decimals written in the model: a matrix rescaled in floating point fails step 2.
"""

from __future__ import annotations

import hashlib
import heapq
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from fractions import Fraction

import highspy
import numba as nb
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

PRIME = 2147483629
UNBOUNDED = 1e15
DUST = 1e-12


class Refused(ValueError):
    "The polytope is not well posed, or a numerical guarantee is missing; the message names the reactions."


class SinglePoint(Refused):
    "Every flux is determined: `point` is the only solution."

    def __init__(self, message: str, point: np.ndarray):
        super().__init__(message)
        self.point = point


# ---------------------------------------------------------------- linear programs

@dataclass(frozen=True)
class LPResult:
    status: str
    x: np.ndarray
    row_dual: np.ndarray
    col_dual: np.ndarray


def new_highs(**options) -> highspy.Highs:
    h = highspy.Highs()
    for key, value in {"output_flag": False, "threads": 1, **options}.items():
        h.setOptionValue(key, value)
    return h


def highs_lp(A, cost, col_lower, col_upper, row_lower, row_upper) -> highspy.HighsLp:
    A = sp.csc_matrix(A)
    lp = highspy.HighsLp()
    lp.num_row_, lp.num_col_ = A.shape
    lp.col_cost_ = np.asarray(cost, dtype=float)
    lp.col_lower_, lp.col_upper_ = np.asarray(col_lower, dtype=float), np.asarray(col_upper, dtype=float)
    lp.row_lower_, lp.row_upper_ = np.asarray(row_lower, dtype=float), np.asarray(row_upper, dtype=float)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    return lp


def solve_lp(A, cost, col_lower, col_upper, row_lower, row_upper, **options) -> LPResult:
    h = new_highs(small_matrix_value=1e-12, **options)
    h.passModel(highs_lp(A, cost, col_lower, col_upper, row_lower, row_upper))
    h.run()
    s = h.getSolution()
    return LPResult(h.modelStatusToString(h.getModelStatus()), np.array(s.col_value), np.array(s.row_dual), np.array(s.col_dual))


def solve_lp_surely(A, cost, col_lower, col_upper, row_lower, row_upper, limit: float = 300.0) -> LPResult:
    "Simplex; interior point with crossover when the simplex ends without an answer."
    for options in (dict(solver="simplex", primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9),
                    dict(solver="ipm", run_crossover="on")):
        out = solve_lp(A, cost, col_lower, col_upper, row_lower, row_upper, time_limit=limit, **options)
        if out.status in ("Optimal", "Infeasible"):
            break
    return out


def equilibrate(S, rounds: int = 30) -> tuple[sp.csc_matrix, np.ndarray, np.ndarray]:
    "diag(r) S diag(c) with entries near 1: geometric means of rows and columns first, then the largest entries. Returns it, r, c."
    A = sp.csc_matrix(S, dtype=float).copy()
    r, c = np.ones(A.shape[0]), np.ones(A.shape[1])

    def geometric(B):
        L = B.copy()
        L.data = np.log(L.data)
        return np.exp(-np.asarray(L.sum(1)).ravel() / np.maximum(np.diff(B.indptr), 1))

    def largest(B, axis):
        m = np.asarray(B.max(axis).todense()).ravel()
        return 1 / np.sqrt(np.where(m > 0, m, 1))

    for q in range(rounds):
        B = abs(A)
        if q < 20:
            a = geometric(sp.csr_matrix(B))
            b = geometric(sp.csr_matrix((sp.diags(a) @ B).T))
        else:
            a, b = largest(B, 1), largest(B, 0)
        A = sp.csc_matrix(sp.diags(a) @ A @ sp.diags(b))
        r *= a
        c *= b
    return A, r, c


# ---------------------------------------------------------------- 1. an interior point

@dataclass
class Interior:
    "What the two linear programs found. `kept` are the fluxes that no bound forces; `held` those that are always zero."

    lb: np.ndarray                  # bounds in use: those given, except the fluxes that `tighten` fixed or released
    ub: np.ndarray
    kept: np.ndarray
    held: np.ndarray
    v: np.ndarray                   # strictly interior point, one value per kept flux
    rhs: np.ndarray                 # -S v of the fixed fluxes
    room: float                     # largest common relative slack of the nonzero bounds
    gap: tuple[float, float]        # largest indicator of a held bound, smallest of a free one: 0 and 1 when all is clear
    way: str
    forced: list[int]
    released: list[int]
    system: tuple[sp.csc_matrix, np.ndarray, np.ndarray]    # equilibrated S[:, kept], its right-hand side, column scales

    @property
    def lower(self) -> np.ndarray:
        return self.lb[self.kept]

    @property
    def upper(self) -> np.ndarray:
        return self.ub[self.kept]


def _tidy(S) -> sp.csc_matrix:
    S = sp.csc_matrix(S, dtype=float).copy()
    S.sum_duplicates()
    S.eliminate_zeros()             # a stored zero would turn the scaling into not-a-number
    return S


def _common_room(A0, c, rb, l, u, limit):
    """Largest common slack z of the nonzero bounds, relative to their size or half-width; z < 0 tells by how much of their size
    all would have to give way. Returns status, scaled point, z, positions of the lower and upper bounds in play, their weights in
    the conflict (sum 1), and the costs of the zero bounds."""
    low, up = np.flatnonzero((l != 0) & np.isfinite(l)), np.flatnonzero((u != 0) & np.isfinite(u))
    n, half = len(l), 0.5 * (u - l)
    wl, wu = np.minimum(half[low], np.abs(l[low])), np.minimum(half[up], np.abs(u[up]))
    ones = lambda k: sp.csc_matrix(np.ones((k, 1)))
    pick = lambda values, at: sp.csc_matrix((values, (np.arange(len(at)), at)), shape=(len(at), n))
    B = sp.bmat([[A0, sp.csc_matrix((A0.shape[0], 1))],
                 [pick(c[low] / wl, low), -ones(len(low))],
                 [pick(-c[up] / wu, up), -ones(len(up))]], format="csc")
    count, m = len(low) + len(up), A0.shape[0]
    out = solve_lp_surely(B, np.r_[np.zeros(n), -1.0], np.r_[np.where(l == 0, 0.0, -np.inf), -np.inf],
                          np.r_[np.where(u == 0, 0.0, np.inf), 1.0], np.r_[rb, l[low] / wl, -u[up] / wu],
                          np.r_[rb, np.full(count, np.inf)], limit)
    z = float(out.x[-1]) if len(out.x) else np.nan
    weights = np.abs(out.row_dual[m:]) if len(out.row_dual) == m + count else np.zeros(count)
    costs = np.abs(out.col_dual[:n]) if len(out.col_dual) >= n else np.zeros(n)
    return out.status, out.x[:n], z, low, up, weights, costs


def _sign_cone(A0, rb, l, u, has_rhs, limit):
    """The cone {A0 y = theta rb, y >= 0 where l = 0, y <= 0 where u = 0}. A zero bound is always tight in the body exactly when it
    is always tight here, provided some point has every nonzero bound slack (the caller checks that). Every flux that can move
    can reach 1, so the indicators are 0 or 1 whatever the units. Returns status, y, theta, bounds, indicators, way."""
    m, n = A0.shape
    lower, upper = np.flatnonzero(l == 0), np.flatnonzero(u == 0)
    at = np.r_[lower, upper]
    sign = np.r_[np.ones(len(lower)), -np.ones(len(upper))]
    k = len(at)
    E = sp.csc_matrix((sign, (np.arange(k), at)), shape=(k, n))
    A = sp.vstack([sp.hstack([A0, sp.csc_matrix(-rb[:, None]), sp.csc_matrix((m, k))]),
                   sp.hstack([E, sp.csc_matrix((k, 1)), -sp.identity(k)])], format="csc")
    top = np.inf if has_rhs else 0.0
    way = "interior point"
    for crossover in ("off", "on"):
        out = solve_lp(A, np.r_[np.zeros(n + 1), -np.ones(k)], np.r_[np.where(l == 0, 0.0, -np.inf), -top, np.zeros(k)],
                       np.r_[np.where(u == 0, 0.0, np.inf), top, np.ones(k)], np.zeros(m + k),
                       np.r_[np.zeros(m), np.full(k, np.inf)], solver="ipm", run_crossover=crossover, time_limit=limit)
        t = out.x[n + 1:] if len(out.x) else np.zeros(k)
        unclear = (t > 1e-6) & (t < 0.99)
        if out.status == "Optimal" and not unclear.any():
            break
        way = "interior point with crossover"
    y, theta = (out.x[:n], float(out.x[n])) if len(out.x) else (np.zeros(n), 0.0)
    return out.status, y, theta, at, t, unclear, way


def find_interior(S, lb, ub, ids=None, tighten: bool = False, room: float = 1e-5, limit: float = 300.0) -> Interior:
    """Always-zero fluxes and a strictly interior point of the body.

    Refused, with names: bounds that cross, are not numbers or are rounding dust; bounds that contradict one another; an unbounded
    body; and nonzero bounds that leave a common relative slack below `room` because they force one another. With tighten=True
    those forced bounds become fixed fluxes instead."""
    S = _tidy(S)
    m, n = S.shape
    lb, ub = np.array(lb, dtype=float).ravel(), np.array(ub, dtype=float).ravel()
    if lb.shape != (n,) or ub.shape != (n,):
        raise Refused("bounds and matrix have different sizes")
    names = np.arange(n).astype(str) if ids is None else np.asarray(ids).astype(str)

    def show(J):
        J = [int(j) for j in J]
        return "; ".join(f"{names[j]} [{lb[j]:.6g}, {ub[j]:.6g}]" for j in J[:8]) + (f"; and {len(J) - 8} more" if len(J) > 8 else "")

    if np.isnan(lb).any() or np.isnan(ub).any() or not np.isfinite(S.data).all():
        raise Refused("not a number in the bounds or the matrix: " + show(np.flatnonzero(np.isnan(lb) | np.isnan(ub))))
    lb[lb <= -UNBOUNDED], ub[ub >= UNBOUNDED] = -np.inf, np.inf
    if len(J := np.flatnonzero((lb > ub) | (lb == np.inf) | (ub == -np.inf))):
        raise Refused("lower bound above upper bound: " + show(J))
    narrow = (lb < ub) & (ub - lb < 1e-9 * np.minimum(np.abs(lb), np.abs(ub)))
    if len(J := np.flatnonzero(((lb != 0) & (np.abs(lb) < DUST)) | ((ub != 0) & (np.abs(ub) < DUST)) | narrow)):
        raise Refused("bounds that are rounding dust (write 0, or equal bounds): " + show(J))

    forced: list[int] = []
    released: list[int] = []
    for _ in range(100):
        free = np.flatnonzero(lb < ub)
        if not len(free):
            raise SinglePoint("every flux is fixed", lb.copy())
        nf = len(free)
        rhs = -(S @ np.where(lb == ub, lb, 0.0))
        l, u, has_rhs = lb[free], ub[free], bool(np.any(rhs != 0))
        fixed_nonzero = np.flatnonzero((lb == ub) & (lb != 0))
        if has_rhs:                 # scaled together with the right-hand side: fixed fluxes of very different size stay visible
            A1, r, c = equilibrate(sp.hstack([S[:, free], sp.csc_matrix(-rhs[:, None])]))
            A0, rb, c = A1[:, :nf], -A1[:, [nf]].toarray().ravel(), c[:nf] / c[nf]
        else:
            A0, r, c = equilibrate(S[:, free])
            rb = np.zeros(m)
        status, y, theta, at, t, unclear, way = _sign_cone(A0, rb, l, u, has_rhs, limit)
        if status != "Optimal" or unclear.any():
            raise Refused(f"the program for the zero bounds did not decide: {status}, {int(unclear.sum())} bounds between 0 and 1: "
                          + show(free[at[unclear]]))
        held = np.zeros(nf, dtype=bool)
        held[at[t <= 0.5]] = True
        k = np.flatnonzero(~held)
        status, x, z, *_ = _common_room(A0[:, k], c[k], rb, l[k], u[k], limit)
        if status == "Optimal" and z >= room:
            break
        # the proviso of the cone fails: ask again with every free flux, so that the answer does not rest on the cone
        status, _, z3, low, up, weight, cost = _common_room(A0, c, rb, l, u, limit)
        J, is_low = np.r_[low, up], np.r_[np.ones(len(low), dtype=bool), np.zeros(len(up), dtype=bool)]
        value = np.r_[l[low], u[up]]
        order = np.argsort(-weight, kind="stable")
        order = order[weight[order] > 1e-7]
        what = "; ".join(f"{names[free[J[a]]]} {'>=' if is_low[a] else '<='} {value[a]:.6g} (weight {weight[a]:.2g})" for a in order[:8])
        what += f"; and {len(order) - 8} more" if len(order) > 8 else ""
        if status == "Infeasible":
            raise Refused("infeasible whatever the caps: the fixed fluxes contradict the irreversible reactions or one another: "
                          + show(fixed_nonzero))
        if status != "Optimal":
            raise Refused(f"the program for the nonzero bounds ended with: {status}")
        if z3 < -1e-7:
            raise Refused(f"infeasible: the bounds contradict one another and would all have to give way by {-z3:.2g} of their size: {what}")
        if z3 >= room:
            raise Refused("the fixed fluxes agree with the mass balance only within rounding; give them values that satisfy it exactly, "
                          "or fix fewer: " + show(fixed_nonzero) if has_rhs else
                          f"internal contradiction: slack {z3:.2g} with all fluxes, {z:.2g} after the program for the zero bounds")
        if not tighten:
            raise Refused(f"the bounds leave a common relative slack of only {abs(z3):.0e} (at least {room:g} is needed); they force one "
                          f"another: {what}. Loosen one of them, or fix the fluxes")
        # the multipliers prove sum(weight * slack) + sum(cost * |flux|) = z: fix all that take part, and release the heaviest
        # bound, which now follows from the others
        zero = free[np.flatnonzero(((l == 0) | (u == 0)) & (cost > 1e-7))]
        lb[zero] = ub[zero] = 0.0
        heaviest = free[J[order[0]]]
        lb[heaviest], ub[heaviest] = -np.inf, np.inf
        released.append(int(heaviest))
        for a in order[1:]:
            j = free[J[a]]
            lb[j] = ub[j] = value[a]
            forced.append(int(j))
    else:
        raise Refused("more than 100 rounds of forced bounds")

    kept, lk, uk = free[k], l[k], u[k]
    x, y = np.clip(x * c[k], lk, uk), y[k] * c[k]
    open_ended = ~np.isfinite(lk) | ~np.isfinite(uk)
    if open_ended.any():            # is there a direction that never meets a wall?
        g = np.random.default_rng(0).normal(size=len(k))
        for sign in (1, -1):
            out = solve_lp_surely(A0[:, k], sign * g, np.where(np.isfinite(lk), 0.0, -1.0), np.where(np.isfinite(uk), 0.0, 1.0),
                                  np.zeros(m), np.zeros(m), limit)
            if out.status != "Optimal" or np.abs(out.x).max() > 1e-3:
                raise Refused("the body is unbounded; give finite bounds to some of: "
                              + show(kept[np.abs(out.x) > 1e-3] if len(out.x) else kept[open_ended]))
    # v = (x + e y) / (1 + e theta): inside every zero bound thanks to y, inside the others for a small enough e
    with np.errstate(divide="ignore", invalid="ignore"):
        a1 = np.where(np.isfinite(lk) & (lk != 0), y - theta * lk, np.inf)
        a2 = np.where(np.isfinite(uk) & (uk != 0), theta * uk - y, np.inf)
        e = min(np.min(np.where(a1 < 0, (x - lk) / -a1, np.inf), initial=np.inf),
                np.min(np.where(a2 < 0, (uk - x) / -a2, np.inf), initial=np.inf), 1 / -theta if theta < 0 else np.inf)
    e = 0.5 * e if np.isfinite(e) else 1.0
    v = (x + e * y) / (1 + e * theta)
    if not ((v > lk) & (v < uk)).all():
        raise Refused("no strictly interior point was found: " + show(kept[(v <= lk) | (v >= uk)]))
    gap = (float(t[t <= 0.5].max(initial=0)), float(t[t > 0.5].min(initial=1)))
    return Interior(lb, ub, kept, free[held], v, rhs, z, gap, way, forced, released, (sp.csc_matrix(A0[:, k]), rb, c[k]))


# ---------------------------------------------------------------- 2. elimination, floating point and exact

@nb.njit(parallel=True, error_model="numpy", cache=True)
def _rref(M, order, tol):
    "Reduced echelon form in place with row pivoting; columns are tried in `order`. Rounding noise becomes an exact zero."
    m, n = M.shape
    pivot = np.full(m, -1)
    r = 0
    for q in range(n):
        j = order[q]
        best = 0.0
        p = -1
        for i in range(r, m):
            if abs(M[i, j]) > best:
                best = abs(M[i, j])
                p = i
        if best <= tol:
            continue
        if p != r:
            for c in range(n):
                x = M[p, c]
                M[p, c] = M[r, c]
                M[r, c] = x
        x = 1 / M[r, j]
        cols = np.flatnonzero(M[r])
        for c in cols:
            M[r, c] *= x
        M[r, j] = 1.0
        for i in nb.prange(m):
            f = M[i, j]
            if i != r and f != 0.0:
                for c in cols:
                    g = f * M[r, c]
                    y = M[i, c] - g
                    M[i, c] = y if abs(y) > 1e-11 * max(abs(g), abs(M[i, c])) else 0.0
                M[i, j] = 0.0
        pivot[r] = j
        r += 1
        if r == m:
            break
    return r, pivot


@nb.njit(parallel=True, cache=True)
def _rref_mod(M, columns, p):
    "Full elimination modulo p on the first `columns` columns, sparsest pivot row first. Returns the row that carries each, or -1."
    m, n = M.shape
    where = np.full(columns, -1)
    used = np.zeros(m, np.int8)
    for j in range(columns):
        q = -1
        best = 1 << 60
        for i in range(m):
            if used[i] == 0 and M[i, j] != 0:
                c = 0
                for t in range(j, n):
                    c += M[i, t] != 0
                if c < best:
                    best = c
                    q = i
        if q < 0:
            continue
        used[q] = 1
        where[j] = q
        b = M[q, j]
        inverse = np.int64(1)
        e = p - 2
        while e > 0:                # Fermat
            if e & 1:
                inverse = inverse * b % p
            b = b * b % p
            e >>= 1
        cols = np.flatnonzero(M[q])
        for c in cols:
            M[q, c] = M[q, c] * inverse % p
        for i in nb.prange(m):
            f = M[i, j]
            if i != q and f != 0:
                for c in cols:
                    M[i, c] = (M[i, c] - f * M[q, c]) % p
    return where


def _residue(x: float, p: int = PRIME) -> int:
    f = Fraction(repr(float(x)))
    return f.numerator % p * pow(f.denominator % p, p - 2, p) % p


def _modular(S, p: int = PRIME) -> np.ndarray:
    "S modulo p, each coefficient read as the decimal written in the model file."
    C = sp.coo_matrix(S)
    M = np.zeros(S.shape, dtype=np.int64)
    values, at = np.unique(C.data, return_inverse=True)
    if len(values):
        np.add.at(M, (C.row, C.col), np.array([_residue(v, p) for v in values], dtype=np.int64)[at])
    return M % p


def exact_rank(S) -> int:
    S = sp.csc_matrix(S)
    return int((_rref_mod(_modular(S), S.shape[1], PRIME) >= 0).sum())


@dataclass
class Basis:
    """v[kept] = t0 + N z for every point of the body, z the free fluxes.

    Fluxes that are proportional to one another form a group; the chains move groups, never single fluxes. A group is measured by
    its representative, and its interval is the intersection of the intervals of its members."""

    free: np.ndarray                # positions of the free fluxes among the kept ones
    basic: np.ndarray               # positions of the dependent ones
    rows: np.ndarray                # the row of S that determines each dependent flux
    N: sp.csr_matrix                # kept x dimension
    t0: np.ndarray                  # constant part: zero unless some flux is fixed at a value
    centre: np.ndarray              # a point of the body, one value per kept flux
    moves: np.ndarray               # kept fluxes that are not constant
    group_of: np.ndarray            # per reaction of the network: its group, or -1
    group_scale: np.ndarray         # per reaction: flux change per unit of the representative
    group_shift: np.ndarray         # per reaction: flux when the representative is 0; the value of a constant flux
    representative: np.ndarray      # position of each representative among the kept fluxes
    lower: np.ndarray               # interval of each group
    upper: np.ndarray
    group_centre: np.ndarray
    group_t0: np.ndarray
    group_N: sp.csr_matrix          # groups x dimension
    free_group: np.ndarray          # the group of each free flux
    basic_group: np.ndarray         # the other groups
    debris: tuple[int, float]       # entries that are zero in exact arithmetic: number, largest effect relative to a slack
    pulled: float                   # share of the accurate interior point that the centre needed

    @property
    def dimension(self) -> int:
        return len(self.free)

    @property
    def groups(self) -> int:
        return len(self.representative)


def eliminate(S: sp.csc_matrix, inner: Interior, at: np.ndarray, ids) -> Basis:
    """Free fluxes chosen by their slack at the point `at` (one value per kept flux), and everything that follows from them.

    The centre is `at` put on the mass balance; if that leaves the body it moves towards the accurate point of `inner`."""
    ids = np.asarray(ids).astype(str)
    kept, l, u, safe = inner.kept, inner.lower, inner.upper, inner.v
    nk = len(kept)
    # floating point: pivots are the fluxes with most slack, on the equilibrated matrix
    A, _, c = equilibrate(S[:, kept])
    with np.errstate(divide="ignore"):
        width = 1 / np.sqrt(1 / (at - l) ** 2 + 1 / (u - at) ** 2)
    F = A.toarray()
    rank, pivot = _rref(F, np.argsort(-width / c, kind="stable"), 1e-9)
    chosen = pivot[:rank]
    free = np.setdiff1d(np.arange(nk), chosen)
    basic = np.sort(chosen)
    d, nb_ = len(free), len(basic)
    T = -F[np.argsort(chosen)][:, free] * c[basic][:, None] / c[free][None, :]
    del F

    # exact: the same elimination modulo a prime decides rank and zero pattern
    fixed = np.flatnonzero((inner.lb == inner.ub) & (inner.lb != 0))
    constant = np.zeros((S.shape[0], 1), dtype=np.int64)
    Fx = _modular(S[:, fixed])
    for a, j in enumerate(fixed):
        constant[:, 0] = (constant[:, 0] - Fx[:, a] * _residue(inner.lb[j])) % PRIME
    M = np.hstack([_modular(S[:, kept[np.r_[basic, free]]]), constant])
    rows = _rref_mod(M, nb_, PRIME)
    rest = np.ones(M.shape[0], dtype=bool)
    rest[rows[rows >= 0]] = False
    if (rows < 0).any() or M[rest][:, :-1].any():
        raise Refused(f"the floating point elimination chose a wrong rank: {nb_} dependent fluxes, {int((rows < 0).sum())} of them dependent "
                      f"on one another, {int(M[rest][:, :-1].any(1).sum())} independent rows left over (a matrix rescaled or merged in "
                      "floating point is no longer exact: redo that with decimals)")
    if M[rest].any():
        raise Refused("the values of the fixed fluxes contradict one another (often by rounding); release one of: " + ", ".join(ids[fixed[:12]]))
    TX, tX = M[rows][:, nb_:-1], M[rows][:, -1]
    if d == 0:
        point = np.where(inner.lb == inner.ub, inner.lb, 0.0)
        point[kept] = safe
        raise SinglePoint("the body is a single point: nothing to sample", point)
    if lost := int(((T == 0) & (TX != 0)).sum()):
        raise Refused(f"the floating point elimination lost {lost} entries of the basis")
    di, dj = np.nonzero((T != 0) & (TX == 0))
    dust = np.abs(T[di, dj])
    T[di, dj] = 0
    N, exact = np.zeros((nk, d)), np.zeros((nk, d), dtype=np.int64)
    N[basic], exact[basic] = T, TX
    N[free, np.arange(d)], exact[free, np.arange(d)] = 1, 1
    t0 = np.zeros(nk)
    if len(fixed):                  # constant part, from a sparse factorisation of the scaled basis with three refinements
        A0, r_, c_ = equilibrate(S[:, kept[basic]])
        B, b = sp.csc_matrix(sp.csr_matrix(A0)[rows]), (r_ * inner.rhs)[rows]
        factor = splu(B)
        y = factor.solve(b)
        for _ in range(3):
            y += factor.solve(b - B @ y)
        t0[basic] = np.where(tX != 0, y * c_, 0.0)

    # groups: rows of N that are proportional modulo the prime
    moves = (exact != 0).any(1)
    first = np.argmax(exact != 0, 1)
    keys: dict = {}
    members: list[list[int]] = []
    is_free = np.zeros(nk, dtype=bool)
    is_free[free] = True
    for i in np.flatnonzero(moves):
        cols = np.flatnonzero(exact[i])
        ratio = exact[i, cols] * pow(int(exact[i, first[i]]), PRIME - 2, PRIME) % PRIME
        q = keys.setdefault((cols.tobytes(), ratio.tobytes()), len(keys))
        if q == len(members):
            members.append([])
        members[q].append(int(i))
    members = [sorted(g, key=lambda i: (not is_free[i], i)) for g in members]
    sparse_N = sp.csr_matrix(N)

    # centre on the mass balance
    size = np.maximum(np.where(np.isfinite(l), np.abs(l), 0), np.where(np.isfinite(u), np.abs(u), 0))
    tol = 1e-9 * np.maximum(1, size)
    for pull in (0, 0.1, 0.3, 0.6, 0.9, 1.0):
        v = t0 + sparse_N @ ((1 - pull) * at[free] + pull * safe[free])
        ok = np.where(moves, (v > l) & (v < u), (t0 >= l - tol) & (t0 <= u + tol))
        if ok.all():
            break
    else:
        raise Refused(f"no centre on the mass balance: {int((~ok).sum())} fluxes leave their bounds, for example "
                      + ", ".join(ids[kept[np.flatnonzero(~ok)[:6]]]))
    slack = np.minimum(u - v, v - l)
    slack = np.where(np.isfinite(slack), slack, 1.0)
    typical = np.where(moves, slack, np.where(size > 0, size, 1.0))
    debris = (len(dust), float(np.max(dust * slack[free][dj] / typical[basic[di]], initial=0.0)))
    if debris[1] > 1e-6:
        raise Refused(f"an entry that is zero in exact arithmetic moves a flux by {debris[1]:.0e} of its slack: rounding is out of control")

    n_all, n = S.shape[1], len(members)
    lower, upper = np.empty(n), np.empty(n)
    group_of, group_scale = np.full(n_all, -1), np.zeros(n_all)
    group_shift = np.where(inner.lb == inner.ub, inner.lb, 0.0)
    group_shift[kept] = v
    group_shift[kept[~moves]] = t0[~moves]
    lead = np.zeros(nk)
    lead[moves] = N[np.flatnonzero(moves), first[moves]]
    for q, g in enumerate(members):
        g = np.array(g)
        a, centre = lead[g] / lead[g[0]], v[g[0]]
        x1, x2 = centre + (l[g] - v[g]) / a, centre + (u[g] - v[g]) / a
        lower[q], upper[q] = np.minimum(x1, x2).max(), np.maximum(x1, x2).min()
        group_of[kept[g]], group_scale[kept[g]], group_shift[kept[g]] = q, a, v[g] - a * centre
    representative = np.array([g[0] for g in members], dtype=np.int64)
    position = {int(i): q for q, i in enumerate(representative)}
    free_group = np.array([position[int(i)] for i in free], dtype=np.int64)
    return Basis(free, basic, rows, sparse_N, t0, v, moves, group_of, group_scale, group_shift, representative, lower, upper,
                 v[representative].copy(), t0[representative], sp.csr_matrix(N[representative]), free_group,
                 np.setdiff1d(np.arange(n), free_group), debris, float(pull))


# ---------------------------------------------------------------- 3. proof in rational arithmetic

@dataclass(frozen=True)
class Proof:
    interior: bool                  # an exact solution with every kept bound strictly slack
    dual: bool                      # y S = 0 on the kept fluxes and strictly signed on every flux declared always zero
    ratio: float                    # how clear the floating point dual vector was: smallest margin over largest residual
    margin: float
    seconds: float

    def __bool__(self) -> bool:
        return self.interior and self.dual


def _solve_exactly(rows: list[dict], b: list, limit: float) -> dict:
    "Exact solution of a square sparse system; rows are {column: Fraction}. The sparsest row is eliminated first."
    rows, b = [dict(r) for r in rows], list(b)
    users: dict = {}
    for i, r in enumerate(rows):
        for j in r:
            users.setdefault(j, set()).add(i)
    heap = [(len(r), i) for i, r in enumerate(rows)]
    heapq.heapify(heap)
    done = [False] * len(rows)
    order = []
    start = time.monotonic()
    while len(order) < len(rows):
        count, i = heapq.heappop(heap)
        if done[i] or count != len(rows[i]):
            continue
        if count == 0 or time.monotonic() - start > limit:
            raise ArithmeticError("singular system" if count == 0 else "time limit of the exact solution")
        j = min(rows[i], key=lambda q: (len(users[q]), q))
        done[i] = True
        order.append((i, j))
        pivot = rows[i][j]
        for q in list(users[j]):
            if done[q]:
                continue
            f = rows[q].pop(j) / pivot
            for a, v in rows[i].items():
                if a == j:
                    continue
                x = rows[q].get(a, 0) - f * v
                if x == 0:
                    if a in rows[q]:
                        del rows[q][a]
                        users[a].discard(q)
                else:
                    rows[q][a] = x
                    users[a].add(q)
            b[q] -= f * b[i]
            heapq.heappush(heap, (len(rows[q]), q))
    x: dict = {}
    for i, j in reversed(order):
        x[j] = (b[i] - sum(v * x[a] for a, v in rows[i].items() if a != j)) / rows[i][j]
    return x


def _dual_vector(S, inner: Interior, limit: float) -> tuple[float, np.ndarray]:
    "Floating point y with y S = 0 on the kept fluxes and the right sign on the held ones. Returns margin over residual, and y."
    held, kept = inner.held, inner.kept
    nz, nk, m = len(held), len(kept), S.shape[0]
    sign = np.where(inner.lb[held] == 0, 1.0, -1.0)
    A0, r, _ = equilibrate(S[:, np.r_[kept, held]])
    A, rb = sp.csr_matrix(A0.T), r * inner.rhs
    top = np.abs(rb).max()
    equal = sp.vstack([A[:nk]] + ([sp.csr_matrix(rb[None, :] / top)] if top > 0 else []))
    e = equal.shape[0]
    B = sp.bmat([[equal, None], [sp.diags(sign) @ A[nk:], -sp.identity(nz)]], format="csc")
    Sk, Sz = S[:, kept], S[:, held]
    best = (0.0, np.zeros(m))
    for options in (dict(solver="ipm", run_crossover="on"), dict(solver="simplex"), dict(solver="ipm", run_crossover="off")):
        out = solve_lp(B, np.r_[np.zeros(m), -np.ones(nz)], np.r_[np.full(m, -np.inf), np.zeros(nz)],
                       np.r_[np.full(m, np.inf), np.ones(nz)], np.zeros(e + nz), np.r_[np.zeros(e), np.full(nz, np.inf)],
                       primal_feasibility_tolerance=1e-9, time_limit=limit, **options)
        if out.status != "Optimal":
            continue
        x = out.x[:m]
        for cut in (0, 1e-13, 1e-11, 1e-9, 1e-7):       # noise becomes zero; every candidate is judged on the original matrix
            y = np.where(np.abs(x) > cut * np.abs(x).max(), x, 0.0) * r
            residual = np.abs(Sk.T @ y) / np.maximum(abs(Sk).T @ np.abs(y), 1e-300)
            margin = sign * (Sz.T @ y) / np.maximum(abs(Sz).T @ np.abs(y), 1e-300)
            if (ratio := float(margin.min()) / max(float(residual.max()), 1e-17)) > best[0]:
                best = (ratio, y)
        if best[0] >= 1e6:
            break
    return best


def prove(S: sp.csc_matrix, inner: Interior, basis: Basis, limit: float = 300.0) -> Proof:
    "The dimension and the always-zero list as a theorem; coefficients and bounds are read as decimals."
    start = time.monotonic()
    kept, held, lb, ub = inner.kept, inner.held, inner.lb, inner.ub
    m = S.shape[0]
    exact = lambda x: Fraction(repr(float(x)))
    R = sp.csr_matrix(S)
    row = [{int(j): exact(x) for j, x in zip(R.indices[a:b], R.data[a:b])} for a, b in zip(R.indptr[:-1], R.indptr[1:])]
    basic_at = {int(kept[b]): a for a, b in enumerate(basis.basic)}
    value = {int(j): exact(lb[j]) for j in np.flatnonzero(lb == ub)}
    fixed = list(value)
    value.update({int(kept[f]): Fraction(float(basis.centre[f])) for f in basis.free})
    x = _solve_exactly([{basic_at[j]: a for j, a in row[i].items() if j in basic_at} for i in basis.rows],
                       [-sum((a * value.get(j, 0) for j, a in row[i].items() if j not in basic_at), Fraction(0)) for i in basis.rows], limit)
    value.update({int(kept[b]): x[a] for a, b in enumerate(basis.basic)})
    balanced = all(sum((a * value.get(j, 0) for j, a in r.items()), Fraction(0)) == 0 for r in row)

    def inside(i, j):
        if not basis.moves[i]:
            return True             # a constant flux may sit on its bound
        return (not np.isfinite(lb[j]) or exact(lb[j]) < value[j]) and (not np.isfinite(ub[j]) or value[j] < exact(ub[j]))

    interior = balanced and all(inside(i, int(j)) for i, j in enumerate(kept))
    if not len(held):
        return Proof(interior, True, np.inf, 1.0, time.monotonic() - start)

    ratio, y0 = _dual_vector(S, inner, limit)
    rest = np.setdiff1d(np.arange(m), basis.rows)
    y = {int(i): Fraction(float(y0[i])).limit_denominator(10**9) for i in rest}
    system: list[dict] = [{} for _ in basis.basic]
    b = [Fraction(0)] * len(basis.basic)
    for a, i in enumerate(basis.rows):
        for j, s in row[i].items():
            if j in basic_at:
                system[basic_at[j]][a] = s
    for i, yi in y.items():
        if yi != 0:
            for j, s in row[i].items():
                if j in basic_at:
                    b[basic_at[j]] -= s * yi
    x = _solve_exactly(system, b, limit)
    y.update({int(i): x[a] for a, i in enumerate(basis.rows)})
    dot = lambda j: sum((exact(S.data[p]) * y[int(S.indices[p])] for p in range(S.indptr[j], S.indptr[j + 1])), Fraction(0))
    margins = [dot(j) * (1 if lb[j] == 0 else -1) for j in held]
    dual = min(margins) > 0 and all(dot(j) == 0 for j in kept) and sum((dot(j) * value[j] for j in fixed), Fraction(0)) == 0
    return Proof(interior, dual, ratio, float(min(margins)), time.monotonic() - start)


# ---------------------------------------------------------------- all together

@dataclass
class Problem:
    "A body ready to sample. `basis` is centred at the interior point; the sampler asks for others with `recentred`."

    S: sp.csc_matrix
    ids: np.ndarray
    inner: Interior
    basis: Basis
    proof: Proof
    fingerprint: int                # of matrix and bounds: mixed with the seed, so that two bodies never share random numbers
    seconds: dict[str, float] = field(default_factory=dict)

    @property
    def dimension(self) -> int:
        return self.basis.dimension

    def recentred(self, at: np.ndarray) -> Basis:
        """The elimination again with the slacks at the point `at` (one value per kept flux). In a narrow body rounding can push that
        centre out; then a point nearer to the accurate one is used."""
        inside = (at > self.inner.lower) & (at < self.inner.upper)
        at = np.where(inside, at, self.inner.v)
        for a in (0, 0.5, 0.9, 1.0):
            try:
                return eliminate(self.S, self.inner, (1 - a) * at + a * self.inner.v, self.ids)
            except Refused:
                if a == 1.0:
                    raise
        raise AssertionError

    def random_vertices(self, count: int, rng: np.random.Generator, threads: int) -> np.ndarray:
        "Optimal points of random linear objectives: count x kept fluxes."
        A, b, c = self.inner.system
        l, u = self.inner.lower / c, self.inner.upper / c

        def one(cost):
            out = solve_lp_surely(A, cost, l, u, b, b)
            return out.x * c if out.status == "Optimal" else None

        with ThreadPoolExecutor(threads) as pool:
            points = [x for x in pool.map(one, [rng.normal(size=len(c)) for _ in range(count)]) if x is not None]
        if len(points) < count // 2 or not np.isfinite(points).all():
            raise Refused(f"only {len(points)} of {count} random optima were found")
        return np.array(points)


def fingerprint(S: sp.csc_matrix, lb, ub) -> int:
    h = hashlib.sha256()
    for a in (S.indptr.astype(np.int64), S.indices.astype(np.int64), S.data, np.asarray(lb, dtype=float), np.asarray(ub, dtype=float)):
        h.update(np.ascontiguousarray(a).tobytes())
    return int.from_bytes(h.digest()[:8], "little")


def prepare(S, lb, ub, ids=None, tighten: bool = False, *, room: float = 1e-5, proof: bool = True) -> Problem:
    """Problem to sample: always-zero and constant fluxes, proportional groups, interior point, dimension, exact proof.

    Raises Refused, with the names of the reactions, when the body is empty, unbounded or too thin for double precision, and when
    the proof fails."""
    clock = time.monotonic
    S = _tidy(S)
    S.sort_indices()
    ids = np.arange(S.shape[1]).astype(str) if ids is None else np.asarray(ids).astype(str)
    t0 = clock()
    inner = find_interior(S, lb, ub, ids, tighten=tighten, room=room)
    if not len(inner.kept):
        raise SinglePoint("every flux is zero or fixed: nothing to sample", np.where(inner.lb == inner.ub, inner.lb, 0.0))
    t1 = clock()
    basis = eliminate(S, inner, inner.v, ids)
    t2 = clock()
    if proof:
        shown = prove(S, inner, basis)
        if not shown:
            raise Refused(f"the exact proof failed: interior point {shown.interior}, always-zero fluxes {shown.dual}")
    else:
        shown = Proof(False, False, 0.0, 0.0, 0.0)
    return Problem(S, ids, inner, basis, shown, fingerprint(S, lb, ub),
                   {"programs": t1 - t0, "elimination": t2 - t1, "proof": clock() - t2})
