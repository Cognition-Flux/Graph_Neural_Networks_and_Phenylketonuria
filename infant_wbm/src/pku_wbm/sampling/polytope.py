"""Preparation of {v : S v = 0, lb <= v <= ub} for sampling, with an exact proof of its dimension.
"""

from __future__ import annotations

class Refused(ValueError):
    "The polytope is not well posed, or a numerical guarantee is missing; the message names the reactions."


def prepare(S, lb, ub, ids, tighten=False):
    "Problem to sample: always-zero and constant fluxes, proportional groups, interior point, dimension, exact proof."
    raise NotImplementedError
