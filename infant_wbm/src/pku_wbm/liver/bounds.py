"""Bounds of one person in one condition.
"""

from __future__ import annotations

def person_bounds(network, condition, person=None, window=0.1, genes=True, skip=()):
    """(lb, ub, info). person None is the average person; k draws every measured flux with default_rng([k, 7]).
    skip: measured fluxes that keep only their physical ceiling. info: dimension, closed_by_genes, blocked, inputs."""
    raise NotImplementedError
