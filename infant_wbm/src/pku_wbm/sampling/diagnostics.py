"""Measures every run and judges it with the criteria of section 10 of the plan.

`ess_rhat` is this project's own version: rank-normalised split R-hat (the larger of bulk and folded) and bulk effective sample
size, as in Vehtari et al. 2021 (doi 10.1214/20-BA1221). `chord_positions` tests a property that only the uniform law has.
"""

from __future__ import annotations

from typing import Any, Mapping

import numba as nb
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import norm

from .kernel import chord_end

RHAT_MAX, ESS_MIN = 1.01, 400
BALANCE_MAX = 1e-6
MOVED_MAX = 1e-10        # what remove_loops may take from the balance of a draw: rounding moves it by less than 1e-12
START_RMS, START_MAX = 1.25, 6.0
CHORD_MEAN, CHORD_SPREAD, CHORD_Z = 0.003, 0.015, 1.3
CONVERGENCE = {"ess", "rhat", "stopped", "collective", "starts", "chord"}     # checks that a longer run can repair


# ---------------------------------------------------------------- convergence

@nb.njit(parallel=True, cache=True)
def _ess_rhat(X, scores):
    N, C, J = X.shape
    M, h, K = N * C, N // 2, 2 * C
    ess = np.zeros(J)
    rhat = np.zeros(J)
    for j in nb.prange(J):
        x0 = np.empty(M)
        for s in range(N):
            for c in range(C):
                x0[s * C + c] = X[s, c, j]
        if not np.isfinite(x0).all() or not x0.max() > x0.min():
            rhat[j] = np.inf
            continue
        for folded in (0, 1):
            x = np.abs(x0 - np.median(x0)) if folded else x0
            z = np.empty(M)
            order = np.argsort(x)
            i = 0
            while i < M:                        # normal score of the average rank, also with ties
                k = i
                while k + 1 < M and x[order[k + 1]] == x[order[i]]:
                    k += 1
                for q in range(i, k + 1):
                    z[order[q]] = scores[i + k + 2]
                i = k + 1
            y = np.empty((K, h))                # every chain in two halves
            for c in range(C):
                for s in range(h):
                    y[c, s] = z[s * C + c]
                    y[C + c, s] = z[(N - h + s) * C + c]
            means = np.empty(K)
            within = 0.0
            for c in range(K):
                means[c] = y[c].mean()
                for s in range(h):
                    y[c, s] -= means[c]
                    within += y[c, s] ** 2
            within /= K * (h - 1)
            between = ((means - means.mean()) ** 2).sum() / (K - 1) * h
            total = (h - 1) / h * within + between / h
            rhat[j] = max(rhat[j], np.sqrt(total / within) if within > 0 else np.inf)
            if folded:
                continue
            tau, previous, t = -1.0, 1e300, 0   # Geyer's initial monotone sequence
            while t + 1 < h // 2 * 2:
                a0 = a1 = 0.0
                for c in range(K):
                    for s in range(h - t):
                        a0 += y[c, s] * y[c, s + t]
                    for s in range(h - t - 1):
                        a1 += y[c, s] * y[c, s + t + 1]
                r0 = 1.0 if t == 0 else 1 - (within - a0 / K / (h - 1)) / total
                pair = r0 + 1 - (within - a1 / K / (h - 1)) / total
                if pair <= 0:
                    break
                previous = min(pair, previous)
                tau += 2 * previous
                t += 2
            ess[j] = K * h / max(tau, 1 / np.log10(K * h))
    return ess, rhat


def ess_rhat(x) -> tuple[np.ndarray, np.ndarray]:
    """Effective draws and split R-hat of x (draws per chain, chains, fluxes). A flux that never moves, or that is not a number
    somewhere, gets 0 effective draws and an infinite R-hat."""
    x = np.ascontiguousarray(x)
    M = x.shape[0] * x.shape[1]
    ranks = np.arange(2 * M + 2) / 2.0
    return _ess_rhat(x, norm.ppf(np.clip((ranks - 0.375) / (M + 0.25), 1e-12, 1 - 1e-12)))


def stopped(x: np.ndarray) -> int:
    "Number of fluxes that some chain never moves, or that hold a value that is not a number."
    return int((~(np.ptp(x, axis=0) > 0)).any(0).sum())


def collective(x: np.ndarray, waves: int = 6) -> np.ndarray:
    """Sums over all free fluxes, which can mix far more slowly than each flux alone: long waves along their list, and the sum of
    squares. x: draws per chain, chains, fluxes; the result has 2 waves + 1 columns."""
    d = x.shape[2]
    spread = x.std((0, 1))
    y = (x - x.mean((0, 1))) / np.where(spread > 0, spread, 1)
    angle = 2 * np.pi * np.arange(1, waves + 1)[:, None] * np.arange(d) / d
    return np.concatenate([y @ np.concatenate([np.cos(angle), np.sin(angle)]).T, (y**2).sum(2, keepdims=True)], 2)


def start_agreement(x: np.ndarray, near_vertices: int) -> tuple[float, float]:
    "Means of the chains that started next to vertices (the last ones) against the others: rms and largest z."
    a, b = (part.mean(0) for part in (x[:, :-near_vertices], x[:, -near_vertices:]))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (a.mean(0) - b.mean(0)) / np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b))
    return float(np.sqrt(np.mean(z**2))), float(np.abs(z).max())


# ---------------------------------------------------------------- uniform law

@nb.njit(parallel=True, error_model="numpy", cache=True)
def _positions(X, l, u, ptr, idx, val):
    "Position of every draw (rows of X) inside its own chord along every direction: directions x draws."
    m, n = len(ptr) - 1, X.shape[0]
    out = np.empty((m, n))
    for q in nb.prange(m):
        for s in range(n):
            hi, lo = 1e300, -1e300
            for p in range(ptr[q], ptr[q + 1]):
                a = (u[idx[p]] - X[s, idx[p]]) / val[p]
                b = (l[idx[p]] - X[s, idx[p]]) / val[p]
                if val[p] < 0:
                    a, b = b, a
                hi = min(hi, a)
                lo = max(lo, b)
            out[q, s] = -lo / (hi - lo) if hi > lo else np.nan
    return out


@nb.njit(parallel=True, error_model="numpy", cache=True)
def _positions_capped(X, l, u, ptr, idx, val, weight, limit):
    "As _positions, under a cap on sum weight |x|; X: groups x draws."
    m, n = len(ptr) - 1, X.shape[1]
    out = np.empty((m, n))
    total = np.zeros(n)
    for i in range(X.shape[0]):
        for s in range(n):
            total[s] += weight[i] * abs(X[i, s])
    for q in nb.prange(m):
        a0, a1 = ptr[q], ptr[q + 1]
        for s in range(n):
            hi, lo = 1e300, -1e300
            for p in range(a0, a1):
                a = (u[idx[p]] - X[idx[p], s]) / val[p]
                b = (l[idx[p]] - X[idx[p], s]) / val[p]
                if val[p] < 0:
                    a, b = b, a
                hi = min(hi, a)
                lo = max(lo, b)
            room = max(limit - total[s], 0.0)
            hi = chord_end(X, s, a0, a1, idx, val, weight, hi, room)
            lo = chord_end(X, s, a0, a1, idx, val, weight, lo, room)
            out[q, s] = -lo / (hi - lo) if hi > lo else np.nan
    return out


def chord_positions(x: np.ndarray, lower: np.ndarray, upper: np.ndarray, directions: sp.csc_matrix, cap=None) -> dict[str, float]:
    """Along any fixed direction, the position of a uniform draw inside its chord is uniform on (0, 1). x: draws per chain, chains,
    groups. It finds a wrong kernel; single walls are the task of `wall_error`, and missing convergence that of R-hat and of the
    comparison of starts. z values take the chains as independent. cap: weights of the groups and limit of their total."""
    C = x.shape[1]
    W = sp.csc_matrix(directions)
    flat, sparse = x.reshape(-1, x.shape[2]), (W.indptr.astype(np.int64), W.indices.astype(np.int64), W.data)
    if cap is None:
        p = _positions(np.ascontiguousarray(flat), lower, upper, *sparse)
    else:
        p = _positions_capped(np.ascontiguousarray(flat.T), lower, upper, *sparse, *cap)
    dead = int(np.isnan(p).any(1).sum())
    if dead == len(p):
        return dict(mean=np.nan, spread=np.nan, z_mean=np.inf, z_spread=np.inf, dead=dead)

    def rms_z(values, expected):
        by_chain = values.reshape(len(p), -1, C).mean(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            return float(np.sqrt(np.nanmean(((by_chain.mean(1) - expected) / (by_chain.std(1, ddof=1) / np.sqrt(C))) ** 2)))

    square = (p - 0.5) ** 2
    return dict(mean=float(np.nanmean(p)), spread=float(12 * np.nanmean(square)), z_mean=rms_z(p, 0.5), z_spread=rms_z(square, 1 / 12), dead=dead)


def wall_error(basis, lb: np.ndarray, ub: np.ndarray, width: np.ndarray) -> float:
    """Largest distance between the walls that the kernel uses and those of the reactions, in units of the typical slack of the group
    or, for a wall farther than that, of its distance to the centre: the last digit of a wall 1e10 slacks away is no error. The chord
    test cannot see a single wall that is slightly off; this comparison sees each one."""
    j = np.flatnonzero(basis.group_of >= 0)
    q, a, b = basis.group_of[j], basis.group_scale[j], basis.group_shift[j]
    one, two = (lb[j] - b) / a, (ub[j] - b) / a
    lower, upper = np.full(basis.groups, -np.inf), np.full(basis.groups, np.inf)
    np.maximum.at(lower, q, np.minimum(one, two))
    np.minimum.at(upper, q, np.maximum(one, two))
    worst = 0.0
    for mine, true in ((basis.lower, lower), (basis.upper, upper)):
        finite = np.isfinite(true)
        if not np.array_equal(finite, np.isfinite(mine)):
            return float("inf")
        unit = np.maximum(width[finite], np.abs(true[finite] - basis.group_centre[finite]))
        worst = max(worst, float(np.max(np.abs(mine[finite] - true[finite]) / unit, initial=0.0)))
    return worst


# ---------------------------------------------------------------- feasibility

def feasibility(S: sp.spmatrix, lb: np.ndarray, ub: np.ndarray, v: np.ndarray) -> dict[str, float]:
    """balance: largest |S v|; relative: the same over the mean turnover of each metabolite; violation: how far any flux is outside
    its bounds (0 or less: inside). v: reactions x draws."""
    R = sp.csr_matrix(S)
    A = abs(R)
    worst, turnover, violation = np.zeros(R.shape[0]), np.zeros(R.shape[0]), -np.inf
    for a in range(0, v.shape[1], 1000):
        q = v[:, a:a + 1000]
        worst = np.maximum(worst, np.abs(R @ q).max(1))
        turnover += (A @ np.abs(q)).sum(1)
        violation = max(violation, float((lb - q.min(1)).max()), float((q.max(1) - ub).max()))
    return dict(balance=float(worst.max()), relative=float(np.max(worst / np.maximum(turnover / v.shape[1], 1e-300))), violation=violation)


# ---------------------------------------------------------------- verdict

def judge(m: Mapping[str, Any]) -> list[str]:
    "Names of the checks of a uniform sample that fail; m holds the measurements of sparse_chr.sample."
    large = m["dimension"] >= 50                # averages over few directions or fluxes have no fixed threshold
    chord = m["chord"]
    tests = dict(
        finite=m["finite"],
        ess=m["ess_min"] >= ESS_MIN,
        rhat=m["rhat_max"] < RHAT_MAX,
        stopped=m["stopped"] == 0,
        collective=not large or (m["collective_ess_min"] >= ESS_MIN and m["collective_rhat_max"] < RHAT_MAX),
        balance=m["relative"] < 1e-6 and m["balance"] <= BALANCE_MAX,
        bounds=m["violation"] <= 0,
        step=m["step_error"] < 1e-6,
        walls=m["wall_error"] < 1e-6,
        starts=m["near_vertices"] >= 16 and m["start_max"] < START_MAX and (not large or m["start_rms"] < START_RMS),
        chord=not large or (abs(chord["mean"] - 0.5) < CHORD_MEAN and abs(chord["spread"] - 1) < CHORD_SPREAD
                            and chord["z_mean"] < CHORD_Z and chord["z_spread"] < CHORD_Z and chord["dead"] == 0),
    )
    if "total_limit" in m:
        tests["cap"] = m["total_max"] <= m["total_limit"] * (1 + 1e-9)
    return [name for name, good in tests.items() if not good]


def judge_remade(m: Mapping[str, Any]) -> list[str]:
    """Names of the failed checks of the draws without loops. A remade flux counts when at least 1 % of the draws use it. The
    balance of the values as they are written, in single precision, is measured (`stored_balance`) but not judged here."""
    tests = dict(
        loops_solved=m["loops_solved"] == m["draws"],
        loops_moved=m["loops_moved"] <= MOVED_MAX,
        loops_ess=m["loops_ess_min"] >= ESS_MIN,
        loops_rhat=m["loops_rhat_max"] < RHAT_MAX,
        loops_balance=m["loops_balance"] <= BALANCE_MAX,
        loops_bounds=m["loops_violation"] <= 0,
    )
    return [name for name, good in tests.items() if not good]


def summary(ids, v: np.ndarray, ess: np.ndarray, rhat: np.ndarray, in_loop: np.ndarray) -> pd.DataFrame:
    """One row per reaction, columns campaign_io.SUMMARY_COLUMNS. v: reactions x draws. ess and rhat: one value per reaction, not a
    number where they do not apply (constant fluxes, and remade fluxes that fewer than 1 % of the draws use)."""
    moves = np.array([row.any() for row in v])
    table = {name: np.zeros(len(v)) for name in ("mean", "sd", "q05", "q25", "q50", "q75", "q95")}
    some = np.flatnonzero(moves)
    table["mean"][some], table["sd"][some] = v[some].mean(1), v[some].std(1)
    ordered = np.sort(v[some], 1)
    for q in (5, 25, 50, 75, 95):               # linear interpolation, as numpy.quantile
        at = q / 100 * (v.shape[1] - 1)
        low = int(at)
        high = min(low + 1, v.shape[1] - 1)
        table[f"q{q:02d}"][some] = ordered[:, low] + (at - low) * (ordered[:, high] - ordered[:, low])
    return pd.DataFrame({"id": np.asarray(ids).astype(str), **table, "ess": np.where(moves, ess, np.nan), "rhat": np.where(moves, rhat, np.nan),
                         "moves": moves, "in_loop": np.asarray(in_loop, dtype=bool)})
