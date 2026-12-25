"""Measures every run and judges it with the criteria of section 10 of the plan.
"""

from __future__ import annotations

def ess_rhat(x):
    "Effective draws and split R-hat of x (draws per chain, chains, fluxes)."
    raise NotImplementedError


def summary(case, v, loops, draws_per_chain, chains=64):
    "One row per reaction, columns campaign_io.SUMMARY_COLUMNS."
    raise NotImplementedError
