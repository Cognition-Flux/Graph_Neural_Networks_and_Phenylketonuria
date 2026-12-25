"""Human-GEM as distributed, corrected, and with the reactions and totals that the liver needs.
"""

from __future__ import annotations

def load_model(version="2.2.0"):
    "The distributed model, read from raw_dir()."
    raise NotImplementedError


def corrected(model):
    "The model with config/human_gem_corrections.csv applied; every equation is compared before its bounds change."
    raise NotImplementedError


def liver(model):
    "campaign_io.Network with LIV_PYGL, LIV_VTAG and the four totals."
    raise NotImplementedError
