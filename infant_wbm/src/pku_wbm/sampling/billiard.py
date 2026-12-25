"""A second sampler with another algorithm, used only as contrast.

Billiard paths are straight lines that reflect on the walls like light on a mirror, in coordinates where the draws are isotropic. A
path of random direction and length is reversible and keeps volumes, so it leaves the uniform law as it is, and only the uniform law.
`contrast` moves draws of sparse_chr along such paths and compares them before and after: if the draws were not uniform, their
averages would drift. It shares neither directions nor kernel with sparse_chr, and takes the walls from the bounds of the reactions.
"""

from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor

import numba as nb
import numpy as np
import scipy.linalg as sla

from .polytope import Problem
from .sparse_chr import Sample


@nb.njit(fastmath=True, error_model="numpy", nogil=True, cache=True)
def _path(z, q, p, w, G, C, L, U, length, most):
    """One path, in place. z, q: position and velocity; p, w: the same measured along the normal of every wall pair; G: normals (unit
    vectors), C = G G'. Returns the number of reflections, negative when the path was cut at `most`."""
    n, d = p.shape[0], z.shape[0]
    left = length
    hits, last = 0, -1
    while True:
        first = 1e300
        for j in range(n):
            t = ((U[j] if w[j] > 0 else L[j]) - p[j]) / w[j] if w[j] != 0 else 1e300
            if t < first:
                first = t
        hit = -1
        if first < left:
            for j in range(n):              # which wall is it? never the one just left, which only answers by rounding
                if w[j] != 0 and j != last and ((U[j] if w[j] > 0 else L[j]) - p[j]) / w[j] <= first:
                    hit = j
                    break
            if hit < 0:
                first = 1e300
                for j in range(n):
                    if w[j] != 0 and j != last:
                        t = ((U[j] if w[j] > 0 else L[j]) - p[j]) / w[j]
                        if t < first:
                            first, hit = t, j
                if first >= left:
                    hit = -1
        step = max(first, 0.0) if hit >= 0 else left
        for j in range(n):
            p[j] += step * w[j]
        for j in range(d):
            z[j] += step * q[j]
        left -= step
        if hit < 0:
            return hits
        twice = 2.0 * w[hit]                # mirror: the velocity along the normal changes its sign
        for j in range(n):
            w[j] -= twice * C[hit, j]
        for j in range(d):
            q[j] -= twice * G[hit, j]
        last = hit
        hits += 1
        if hits >= most:
            return -hits


@nb.njit(nogil=True, error_model="numpy", cache=True)
def _walk(z, G, C, L, U, length, paths, seed, most):
    np.random.seed(seed)
    n, d = G.shape
    p, w, q = np.empty(n), np.empty(n), np.empty(d)
    hits = rejected = 0
    for _ in range(paths):
        for j in range(d):
            q[j] = np.random.standard_normal()
        p[:] = G @ z
        w[:] = G @ q
        start = z.copy()
        r = _path(z, q, p, w, G, C, L, U, length * (0.5 + np.random.random()), most)
        hits += abs(r)
        p[:] = G @ z
        outside = 0.0
        for j in range(n):
            outside = max(outside, L[j] - p[j], p[j] - U[j])
        if r < 0 or outside > 1e-7:         # stay: the paths are reversible, so the law is kept
            z[:] = start
            rejected += 1
    return hits, rejected


def contrast(problem: Problem, result: Sample, points: int = 360, paths: int = 4, length: float = 2.0, seed: int = 5,
             threads: int = 3) -> dict:
    """`paths` billiard paths for each of `points` draws of result. Compares five functions of every group of fluxes before and after
    (value, square, size, sign, distance to the nearest wall). Returns rms_z (one per function), max_z, reflections per path,
    rejected paths, start_outside (how far the draws are outside the walls: below 0 when all are inside), the median correlation
    between start and end, and seconds. A correlation near 0 tells that the paths were long enough to see any drift."""
    clock = time.monotonic()
    basis, inner = result.basis, problem.inner
    at = np.flatnonzero(basis.moves)
    kept, free = inner.kept[at], inner.kept[basis.free]
    X = result.v[free]
    centre, spread = X.mean(1), X.std(1)
    Z = ((X - centre[:, None]) / spread[:, None]).T
    # isotropic coordinates: v = centre + spread * (T z), with T the Cholesky factor of a slightly shrunk covariance
    T = np.linalg.cholesky(0.95 * (Z.T @ Z) / len(Z) + 0.05 * np.eye(basis.dimension))
    A = (basis.N.toarray()[at] * spread) @ T
    size = np.linalg.norm(A, axis=1)
    A /= size[:, None]
    middle = (basis.t0 + basis.N @ centre)[at]
    low, high = (inner.lb[kept] - middle) / size, (inner.ub[kept] - middle) / size
    # proportional fluxes share a normal: keep one of each group, with the nearest walls of all
    group, n = basis.group_of[kept], basis.groups
    lead = np.full(n, -1)
    lead[group[::-1]] = np.arange(len(at))[::-1]
    same = np.einsum("ij,ij->i", A, A[lead[group]]) > 0
    L, U = np.full(n, -np.inf), np.full(n, np.inf)
    np.maximum.at(L, group, np.where(same, low, -high))
    np.minimum.at(U, group, np.where(same, high, -low))
    G = np.ascontiguousarray(A[lead])
    C = G @ G.T
    pick = np.random.default_rng(seed).choice(len(Z), points, replace=False)
    z = np.ascontiguousarray(sla.solve_triangular(T, Z[pick].T, lower=True).T)
    before = z @ G.T
    _walk(z[0].copy(), G, C, L, U, 1e-9, 1, 0, 10)      # compile in this thread
    with ThreadPoolExecutor(threads) as pool:
        info = list(pool.map(lambda i: _walk(z[i], G, C, L, U, length, paths, seed * 1000 + i, 200000), range(points)))
    after = z @ G.T
    scores = []
    for f in (lambda x: x, np.square, np.abs, lambda x: x > 0, lambda x: np.minimum(x - L, U - x)):
        change = f(after).astype(float) - f(before)
        s = change.std(0, ddof=1)
        scores.append(change.mean(0)[s > 0] / (s[s > 0] / np.sqrt(points)))
    alike = [np.corrcoef(before[:, j], after[:, j])[0, 1] for j in range(0, n, max(1, n // 600))]
    return dict(rms_z=[float(np.sqrt(np.mean(s**2))) for s in scores], max_z=float(max(np.abs(s).max() for s in scores)),
                reflections=sum(h for h, _ in info) / points / paths, rejected=sum(r for _, r in info),
                start_outside=float(max((L - before).max(), (before - U).max())), correlation=float(np.median(alike)),
                seconds=round(time.monotonic() - clock, 1))
