"""Coordinate hit-and-run with a few frozen sparse bases; the kernel is in _sweeps.cpp.
"""

from __future__ import annotations

def sample(problem, draws=10240, chains=64, burn=2000, thin=30, bases=12, seed=1, threads=3):
    "Uniform draws: result.v (reactions x draws, float64), result.checks (dict), result.failed (names of failed checks)."
    raise NotImplementedError
