"""Coordinate hit-and-run with a few frozen sparse bases; the kernel is in _sweeps.cpp.

Every chain moves one free flux at a time, with the dependent fluxes that follow it, to a uniform point of the chord. Which fluxes
are free decides how fast the chains mix. Short pilot runs measure the typical slack of every group of fluxes; from it come
`bases` sets of free fluxes, by exchanges that end when no coefficient, in units of slack, exceeds 2 (the rule of Schork and
Gondzio 2020). They are then frozen: a mixture of fixed kernels, chosen without looking at the state, keeps the uniform law exactly.
Every sweep takes the vectors of a basis in a new random order (see _sweeps.cpp for what a fixed order does).
The scheme adapts Hazelton 2015 (doi 10.1214/15-AOAS805) and Hazelton et al. 2021 (doi 10.1093/biomet/asaa083) to real-valued fluxes
with two bounds.

Same problem, seed and settings give the same bytes with any number of threads.
"""

from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from typing import Any

import numba as nb
import numpy as np
import scipy.sparse as sp

from . import diagnostics as dg
from .kernel import get_kernel
from .polytope import Basis, Problem, Refused

LANES = 8                       # chains that share a thread and a vector register


# ---------------------------------------------------------------- directions

@dataclass(frozen=True)
class Directions:
    "`count` bases of `dimension` sparse vectors each, in units of the groups; positive entries of a vector come first."

    ptr: np.ndarray
    mid: np.ndarray
    idx: np.ndarray
    val: np.ndarray
    dimension: int
    count: int

    def matrix(self, groups: int, which: int | None = None) -> sp.csc_matrix:
        a, b = (0, self.count * self.dimension) if which is None else (which * self.dimension, (which + 1) * self.dimension)
        p, q = self.ptr[a], self.ptr[b]
        return sp.csc_matrix((self.val[p:q], self.idx[p:q].astype(np.int64), self.ptr[a:b + 1] - p), shape=(groups, b - a))


def _directions(basis: Basis, tableaus) -> Directions:
    "tableaus: (T, dependent groups, free groups); vector j moves free group j by 1 and the dependent ones by T[:, j]."
    d = basis.dimension
    vec, idx, val = [], [], []
    for q, (T, dependent, free) in enumerate(tableaus):
        i, j = np.nonzero(T)
        vec += [q * d + j, q * d + np.arange(d)]
        idx += [dependent[i], free]
        val += [T[i, j], np.ones(d)]
    vec, idx, val = (np.concatenate(a) for a in (vec, idx, val))
    if not (np.isfinite(val).all() and (val != 0).all()):
        raise Refused("a direction of the sampler has a coefficient that is not a finite number")
    order = np.lexsort((idx, val < 0, vec))
    vec, idx, val = vec[order], idx[order], val[order]
    size = len(tableaus) * d
    ptr = np.r_[0, np.cumsum(np.bincount(vec, minlength=size))].astype(np.int64)
    mid = ptr[:-1] + np.bincount(vec[val > 0], minlength=size)
    return Directions(ptr, mid.astype(np.int64), idx.astype(np.uint32), val, d, len(tableaus))


def _first_tableau(basis: Basis):
    return basis.group_N[basis.basic_group].toarray(), basis.basic_group.copy(), basis.free_group.copy()


@nb.njit(error_model="numpy", nogil=True, cache=True)
def _exchange(T, dependent, free, width, limit, most):
    "Exchanges a free and a dependent group while some coefficient, in units of the widths, exceeds the limit. In place."
    m, d = T.shape
    count = 0
    worst = 0.0
    for _ in range(60):
        changed = 0
        worst = 0.0
        for j in range(d):
            best, p = 0.0, -1
            for i in range(m):
                x = abs(T[i, j]) * width[free[j]] / width[dependent[i]]
                if x > best:
                    best, p = x, i
            worst = max(worst, best)
            if best > limit and count < most:
                pivot = T[p, j]
                count += 1
                changed += 1
                rows = np.flatnonzero(T[:, j])
                cols = np.flatnonzero(T[p, :])
                for i in rows:
                    if i != p:
                        f = T[i, j] / pivot
                        for c in cols:
                            if c != j:
                                g = f * T[p, c]
                                x = T[i, c] - g
                                T[i, c] = x if abs(x) > 1e-11 * max(abs(g), abs(T[i, c])) else 0.0
                        T[i, j] = f
                for c in cols:
                    if c != j:
                        T[p, c] = -T[p, c] / pivot
                T[p, j] = 1 / pivot
                dependent[p], free[j] = free[j], dependent[p]
        if changed == 0:
            break
    return count, worst


def _new_bases(basis: Basis, width: np.ndarray, count: int, noise: float, rng: np.random.Generator, threads: int):
    "`count` bases, each from the widths times log-normal noise. Returns the directions and the largest coefficient left."
    widths = [width * np.exp(rng.normal(0, noise, basis.groups)) for _ in range(count)]

    def one(w):
        T, dependent, free = _first_tableau(basis)
        _, worst = _exchange(T, dependent, free, w, 2.0, 20000)
        return (T, dependent, free), worst

    first = one(widths[0])      # in this thread: it may have to compile
    with ThreadPoolExecutor(threads) as pool:
        made = [first, *pool.map(one, widths[1:])]
    return _directions(basis, [t for t, _ in made]), float(max(w for _, w in made))


# ---------------------------------------------------------------- chains

def _on_balance(basis: Basis, x: np.ndarray) -> np.ndarray:
    "Dependent groups computed again from the free ones (groups x chains): rounding does not build up."
    y = basis.group_t0[:, None] + basis.group_N @ x[basis.free_group]
    y[basis.free_group] = x[basis.free_group]
    return np.ascontiguousarray(y)


def run_chains(basis: Basis, directions: Directions, starts: np.ndarray, draws: int, thin: int, burn: int, entropy: tuple[int, ...],
               threads: int, cap: tuple[np.ndarray, float] | None = None) -> np.ndarray:
    """draws x chains x groups: states `thin` sweeps apart, after `burn` sweeps. starts: chains x groups. cap: weight of every group
    and limit of the weighted total, for the kernel of budget.py."""
    chains = len(starts)
    kernel = get_kernel()
    lu = np.stack([basis.lower, basis.upper], 1).copy()
    out = np.empty((draws, chains, basis.groups))
    seeds = np.random.SeedSequence(entropy).spawn(chains // LANES)
    D = directions

    def lanes(a):
        rng = np.random.default_rng(seeds[a])
        at = slice(a * LANES, (a + 1) * LANES)
        x = np.ascontiguousarray(starts[at].T).copy()
        state = rng.integers(1, 2**63, LANES + 1).astype(np.uint64)      # one more for the order of the sweeps

        def walk(sweeps):
            seq = rng.integers(0, D.count, sweeps)
            if cap is None:
                kernel.sweeps(x, seq, D.dimension, D.ptr, D.mid, D.idx, D.val, lu, state)
            else:
                kernel.sweeps_capped(x, seq, D.dimension, D.ptr, D.mid, D.idx, D.val, lu, state, cap[0], cap[1])

        if burn:
            walk(burn)
        for s in range(draws):
            walk(thin)
            x = _on_balance(basis, x)
            out[s, at] = x.T

    if kernel.name == "numba":  # compile in this thread, on a sweep that is thrown away
        tiny = np.ascontiguousarray(starts[:LANES].T).copy()
        state, none = np.ones(LANES + 1, dtype=np.uint64), np.zeros(0, dtype=np.int64)
        kernel.sweeps(tiny, none, D.dimension, D.ptr, D.mid, D.idx, D.val, lu, state)
        if cap is not None:
            kernel.sweeps_capped(tiny, none, D.dimension, D.ptr, D.mid, D.idx, D.val, lu, state, cap[0], cap[1])
    with ThreadPoolExecutor(threads) as pool:
        list(pool.map(lanes, range(chains // LANES)))
    return out


def _typical_slack(basis: Basis, x: np.ndarray, capped: bool = False) -> np.ndarray:
    x = x.reshape(-1, basis.groups)[-4000:]
    slack = np.median(np.maximum(np.minimum(x - basis.lower, basis.upper - x), 0), 0)
    if capped:                  # the cap stops most fluxes long before their walls
        slack = np.minimum(slack, x.std(0))
    return np.maximum(slack, 1e-3 * np.maximum(x.std(0), 1e-12))


def _step_error(basis: Basis, matrix: sp.csc_matrix, width: np.ndarray) -> float:
    "Largest inconsistency of the vectors of one basis with the balance, in units of slack, for the longest step of each."
    X = matrix.tocsr()
    scale = sp.diags(1 / width)
    error = sp.csr_matrix(scale @ (basis.group_N @ X[basis.free_group] - X))
    longest = np.asarray(abs(scale @ X).max(0).todense()).ravel()
    return float(np.max(np.abs((error @ sp.diags(1 / longest)).tocsc().data), initial=0.0))


# ---------------------------------------------------------------- the sampler

@dataclass
class Sample:
    v: np.ndarray                   # reactions x draws; draw s of chain c is column s * chains + c
    x: np.ndarray                   # draws per chain x chains x groups
    basis: Basis
    checks: dict[str, Any]
    failed: list[str]
    ess: np.ndarray                 # per group
    rhat: np.ndarray
    history: list[dict[str, Any]]   # one entry per attempt: spacing and failed checks
    seconds: dict[str, float] = field(default_factory=dict)


def to_fluxes(problem: Problem, basis: Basis, x: np.ndarray) -> np.ndarray:
    "Reactions x draws, on the mass balance; constant fluxes are exactly constant."
    inner = problem.inner
    draws = x.shape[0] * x.shape[1]
    v = np.repeat(np.where(inner.lb == inner.ub, inner.lb, 0.0)[:, None], draws, 1)
    kept = basis.t0[:, None] + basis.N @ x.reshape(draws, basis.groups)[:, basis.free_group].T
    kept[~basis.moves] = basis.t0[~basis.moves][:, None]
    v[inner.kept] = kept
    return v


def sample(problem: Problem, draws: int = 10240, chains: int = 64, burn: int = 2000, thin: int = 30, bases: int = 12, seed: int = 1,
           threads: int = 3, *, longer: int = 3, cap=None) -> Sample:
    """Uniform draws of the body: result.v (reactions x draws, float64), result.checks (dict), result.failed (names of failed checks).

    Half of the chains start at the centre and half next to vertices, and both halves must agree. When only convergence checks
    fail, the chains go on from where they are with twice the spacing, at most `longer` times. The seed is mixed with a
    fingerprint of the bounds: with the seed alone, healthy and PKU draws of the same number would be correlated. cap: a
    budget.Cap, for draws under a limit of the total flux."""
    if chains % (2 * LANES) or draws % chains or draws // chains < 8:
        raise ValueError(f"chains must be a multiple of {2 * LANES}, and draws a multiple of chains with at least 8 draws each")
    nb.set_num_threads(min(threads, nb.config.NUMBA_NUM_THREADS))
    seconds: dict[str, float] = {}
    clock = [time.monotonic()]

    def lap(name):
        now = time.monotonic()
        seconds[name] = seconds.get(name, 0.0) + now - clock[0]
        clock[0] = now

    key = problem.fingerprint
    rng = np.random.default_rng([seed, key])
    stage = iter(range(1, 1000))
    entropy = lambda: (seed, key, next(stage))
    inner = problem.inner
    vertices = problem.random_vertices(chains // 2, rng, threads)
    lap("vertices")

    on_groups = (lambda basis: None) if cap is None else cap.on_groups
    slack = lambda basis, x: _typical_slack(basis, x, cap is not None)

    def pilot(basis, count):
        "Two short runs: with the plain basis, then with four bases made from its slacks."
        under = on_groups(basis)
        x = run_chains(basis, _directions(basis, [_first_tableau(basis)]), np.tile(basis.group_centre, (count, 1)), 30, 10, 0, entropy(),
                       threads, under)
        some, _ = _new_bases(basis, slack(basis, x[10:]), 4, 0.7, rng, threads)
        return run_chains(basis, some, x[-1], 40, 10, 0, entropy(), threads, under)[10:]

    basis = problem.recentred(0.9 * np.clip(vertices.mean(0), inner.lower, inner.upper) + 0.1 * inner.v if cap is None else cap.start)
    average = pilot(basis, 16).reshape(-1, basis.groups).mean(0)
    basis = problem.recentred(basis.t0 + basis.N @ average[basis.free_group])
    width = slack(basis, pilot(basis, chains))
    directions, largest = _new_bases(basis, width, bases, 0.7, rng, threads)
    if not (np.isfinite(width).all() and (width > 0).all() and (basis.lower < basis.upper).all()):
        raise Refused("a group of fluxes has an empty interval, or a slack that is not a number")
    with ThreadPoolExecutor(threads) as pool:
        step = max(pool.map(lambda q: _step_error(basis, directions.matrix(basis.groups, q), width), range(bases)))
    lap("pilots and bases")

    starts = np.tile(basis.group_centre, (chains, 1))
    near = _next_to(basis, vertices[:, basis.representative], cap)
    under = on_groups(basis)
    if len(near):               # the last half; fewer vertices than chains are used in turn
        starts[chains // 2:] = near[np.arange(chains // 2) % len(near)]
    test_directions = _test_directions(basis, width, seed, key, threads)

    history = []
    x = None
    for attempt in range(longer + 1):
        spacing = thin * 2**attempt
        x = run_chains(basis, directions, starts if x is None else x[-1].copy(), draws // chains, spacing, burn if x is None else 0,
                       entropy(), threads, under)
        lap("chains")
        v = to_fluxes(problem, basis, x)
        ess, rhat = dg.ess_rhat(x)
        rms, top = dg.start_agreement(x, chains // 2)
        together_ess, together_rhat = dg.ess_rhat(dg.collective(x[:, :, basis.free_group]))
        last = x[-max(1, 2560 // chains):]
        checks = dict(dimension=basis.dimension, groups=basis.groups, constant=int((~basis.moves).sum()), always_zero=len(inner.held),
                      room=inner.room, debris=basis.debris[1], pulled=basis.pulled, exchange=largest, step_error=step,
                      wall_error=dg.wall_error(basis, inner.lb, inner.ub, width), spacing=spacing,
                      finite=bool(np.isfinite(v).all()), ess_min=float(ess.min()), ess_median=float(np.median(ess)),
                      rhat_max=float(rhat.max()), stopped=dg.stopped(x),
                      collective_ess_min=float(together_ess.min()), collective_rhat_max=float(together_rhat.max()), start_rms=rms, start_max=top,
                      near_vertices=len(near), chord=dg.chord_positions(last, basis.lower, basis.upper, test_directions, under),
                      largest=float(np.abs(v).max()), **dg.feasibility(problem.S, inner.lb, inner.ub, v))
        if cap is not None:
            total = np.concatenate([cap.weight @ np.abs(v[:, a:a + 1000]) for a in range(0, draws, 1000)])
            checks.update(total_limit=cap.limit, total_least=cap.least, total_mean=float(total.mean()), total_max=float(total.max()))
        failed = dg.judge(checks)
        history.append(dict(spacing=spacing, failed=failed))
        lap("diagnostics")
        if not set(failed) & dg.CONVERGENCE:
            break
    return Sample(v, x, basis, checks, failed, ess, rhat, history, {k: round(t, 2) for k, t in seconds.items()})


def _next_to(basis: Basis, points: np.ndarray, cap=None) -> np.ndarray:
    """Vertices (points x groups) pulled a little towards the centre (under a cap, until they are below it), on the balance and
    strictly inside; those that fail are left out."""
    near = []
    for p in points:
        for pull in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3):
            y = _on_balance(basis, (basis.group_centre + (1 - pull) * (p - basis.group_centre))[:, None])[:, 0]
            if ((y > basis.lower) & (y < basis.upper)).all():
                near.append(y if cap is None else cap.pull_under(basis, y))
                break
    return np.array(near)


def _test_directions(basis: Basis, width: np.ndarray, seed: int, key: int, threads: int, count: int = 600, parts: int = 3) -> sp.csc_matrix:
    "Directions for the test of the uniform law: sums of three vectors of new bases, which the chains never use."
    rng = np.random.default_rng([seed, key, 77])
    X = _new_bases(basis, width, 2, 1.5, rng, min(2, threads))[0].matrix(basis.groups)
    J = rng.integers(0, X.shape[1], (count, parts))
    scale = np.maximum.reduceat(np.abs(X.data) / width[X.indices], X.indptr[:-1])
    weight = rng.normal(size=(count, parts)) / scale[J]
    mix = sp.csc_matrix((weight.ravel(), (J.ravel(), np.repeat(np.arange(count), parts))), shape=(X.shape[1], count))
    W = sp.csc_matrix(X @ mix)
    W.eliminate_zeros()
    return W
