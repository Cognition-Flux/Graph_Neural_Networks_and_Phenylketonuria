"""Uniform draws under a cap on the total flux, the alternative to removing loops.

The body {S v = 0, lb <= v <= ub, sum weight |v| <= limit} is convex, and along any direction the total is convex and piecewise
linear, so the sampler of sparse_chr works on it with exact chords (`sweeps_capped` in _sweeps.cpp).
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .polytope import Basis, Problem, Refused, equilibrate, solve_lp_surely


class Cap:
    "sum weight |v| <= limit, one weight per reaction. `least` is the smallest total that the body allows."

    def __init__(self, problem: Problem, weight: np.ndarray, limit: float):
        self.weight, self.limit = np.asarray(weight, dtype=float), float(limit)
        inner = problem.inner
        l, u = inner.lb.copy(), inner.ub.copy()
        l[inner.held] = u[inner.held] = 0.0
        A, _, c = equilibrate(problem.S)
        zero = np.zeros(A.shape[0])
        cost = (self.weight + 1e-9) * c             # the small part keeps fluxes of weight 0 from wandering
        out = solve_lp_surely(sp.hstack([A, -A]), np.r_[cost, cost], np.r_[np.maximum(l, 0), np.maximum(-u, 0)] / np.r_[c, c],
                              np.r_[np.maximum(u, 0), np.maximum(-l, 0)] / np.r_[c, c], zero, zero)
        if out.status != "Optimal":
            raise Refused(f"the program for the least total flux ended with: {out.status}")
        least = (out.x[:len(c)] - out.x[len(c):]) * c
        self.least = self.total(least)
        if not self.limit > self.least * (1 + 1e-6):
            raise Refused(f"the cap of {self.limit:g} on the total flux is not above the least total that the bounds allow, {self.least:.6g}")
        centre = np.where(inner.lb == inner.ub, inner.lb, 0.0)
        centre[inner.kept] = inner.v
        share = min(0.5, 0.5 * (self.limit - self.least) / max(self.total(centre) - self.least, 1e-300))
        self.start = ((1 - share) * least + share * centre)[inner.kept]     # inside every bound and under the cap

    def total(self, v: np.ndarray) -> float:
        return float(self.weight @ np.abs(v))

    def on_groups(self, basis: Basis) -> tuple[np.ndarray, float]:
        "Weight of every group, and what the constant fluxes leave of the limit."
        q = basis.group_of
        moving = q >= 0
        if np.any(np.abs(basis.group_shift[moving & (self.weight > 0)]) > 1e-9):
            raise Refused("a cap on the total flux needs groups that pass through zero; some flux is fixed at a value")
        weight = np.bincount(q[moving], weights=self.weight[moving] * np.abs(basis.group_scale[moving]), minlength=basis.groups)
        room = self.limit - float(self.weight[~moving] @ np.abs(basis.group_shift[~moving]))
        if not weight @ np.abs(basis.group_centre) < room:
            raise Refused("the centre of the body is above the cap on the total flux")
        return weight, room

    def pull_under(self, basis: Basis, y: np.ndarray) -> np.ndarray:
        "The point y (one value per group), moved towards the centre until its total is 0.1 % under the limit."
        weight, room = self.on_groups(basis)
        total = lambda t: weight @ np.abs(basis.group_centre + t * (y - basis.group_centre))
        goal = max(0.999 * room, 0.5 * (room + total(0)))
        if total(1.0) <= goal:
            return y
        low, high = 0.0, 1.0
        for _ in range(60):
            half = 0.5 * (low + high)
            low, high = (half, high) if total(half) <= goal else (low, half)
        return basis.group_centre + low * (y - basis.group_centre)


def flux_weights(S, exchange, rows) -> np.ndarray:
    """1 for every reaction, 0 for exchanges and for the columns that only add up others (all their rows are of kind "total")."""
    is_total = np.asarray(rows["kind"] == "total")
    only_totals = np.array([is_total[S.indices[a:b]].all() for a, b in zip(S.indptr[:-1], S.indptr[1:])])
    return np.where(np.asarray(exchange, dtype=bool) | only_totals, 0.0, 1.0)


def sample_capped(problem: Problem, weight: np.ndarray, limit: float, **settings):
    "Uniform draws with sum weight |v| <= limit; the same result as sparse_chr.sample, with three more measurements and one more check."
    from .sparse_chr import sample

    return sample(problem, cap=Cap(problem, weight, limit), **settings)
