"""One run of the campaign: load a case, sample, remove loops, check, write.
"""

from __future__ import annotations

def run_unit(params, out_dir, threads=3):
    """params: instance, case, seed, draws, and optionally total_flux_cap. Writes with campaign_io.write_run into out_dir and
    returns {"files": [...], "checks": {...}}. Raises campaign.CheckFailed with the names of the checks that did not pass."""
    raise NotImplementedError
