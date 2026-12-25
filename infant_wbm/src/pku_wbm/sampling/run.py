"""One run of the campaign: load a case, sample, remove loops, check, write."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping

import numpy as np

CHAINS = 64


def run_unit(params: Mapping[str, Any], out_dir: str | Path, threads: int = 3) -> dict[str, Any]:
    """params: instance, case, seed, draws, and optionally total_flux_cap. Writes with campaign_io.write_run into out_dir and
    returns {"files": [...], "checks": {...}}. Raises campaign.CheckFailed with the names of the checks that did not pass.

    With total_flux_cap (mmol/gDW/h, exchanges not counted) the draws are uniform under that cap and no loop is removed: `v` holds
    them as they are, and `v_uniform` is empty."""
    from .. import campaign_io as io
    from ..campaign import CheckFailed
    from .polytope import Refused, prepare

    case = io.load_case(params["instance"], params["case"])
    seed, draws, cap = int(params.get("seed", 1)), int(params.get("draws", 10240)), params.get("total_flux_cap")
    try:
        problem = prepare(case.S, case.lb, case.ub, case.ids)
        make = _without_loops if cap is None else _under_a_cap
        out = make(case, problem, draws, seed, threads, cap)
    except Refused as e:                        # the same input gives the same answer: not an error to try again
        raise CheckFailed(["refused"], {"reason": str(e)}) from e
    checks = dict(out["checks"], proof_interior=problem.proof.interior, proof_dual=problem.proof.dual, failed=out["failed"])
    if out["failed"]:
        raise CheckFailed(out["failed"], checks)
    # one entry only: safetensors writes several in no fixed order, and the same run must give the same bytes
    meta = {"run": json.dumps(dict(instance=params["instance"], case=params["case"], seed=seed, draws=draws, chains=CHAINS, total_flux_cap=cap,
                                   order="draw s of chain c is row s * chains + c", unit="mmol/gDW/h (growth: 1/h)"), sort_keys=True)}
    files = io.write_run(Path(out_dir), out["v"], out["rxn"], out["v_uniform"], out["rxn_uniform"], out["summary"], meta)
    return {"files": files, "checks": checks}


def _by_reaction(problem, basis, values: np.ndarray) -> np.ndarray:
    "A value per group as a value per reaction."
    return np.where(basis.group_of >= 0, values[np.maximum(basis.group_of, 0)], np.nan)


def _stored(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    "The rows that ever differ from zero, as draws x reactions in single precision, and their positions."
    rxn = np.flatnonzero([row.any() for row in v])
    return v[rxn].T.astype(np.float32), rxn


def _stored_balance(S, v32: np.ndarray, rxn: np.ndarray) -> float:
    A = S.tocsc()[:, rxn].tocsr()
    return max(float(np.abs(A @ v32[a:a + 1000].T.astype(np.float64)).max()) for a in range(0, len(v32), 1000))


def _without_loops(case, problem, draws: int, seed: int, threads: int, cap) -> dict[str, Any]:
    from . import diagnostics as dg
    from .loops import loop_space, remove_loops
    from .sparse_chr import sample

    J, dimension = loop_space(case.S, case.lb, case.ub, case.network.reactions["exchange"].to_numpy())
    in_loop = np.isin(np.arange(case.S.shape[1]), J)
    for thin in (30, 60, 120):                  # again with more spacing only when the remade fluxes alone have not converged
        r = sample(problem, draws=draws, chains=CHAINS, thin=thin, seed=seed, threads=threads)
        remade, solved, moved = remove_loops(case.S, case.lb, case.ub, r.v, J, threads)
        used = ((remade != 0).mean(1) >= 0.01) & (np.ptp(remade, axis=1) > 1e-12)
        e, h = dg.ess_rhat(remade[used].T.reshape(draws // CHAINS, CHAINS, -1))
        v_uniform, rxn_uniform = _stored(r.v * in_loop[:, None]) if len(J) else (np.zeros((draws, 0), np.float32), J)
        v = r.v
        v[J] = remade
        kept, rxn = _stored(v)
        after = dg.feasibility(case.S, case.lb, case.ub, v)
        checks = dict(r.checks, draws=draws, loop_reactions=len(J), loop_dimension=dimension, loops_solved=int(solved.sum()),
                      loops_moved=float(moved.max()),
                      loops_used=int(used.sum()), loops_ess_min=float(e.min(initial=np.inf)), loops_rhat_max=float(h.max(initial=0.0)),
                      loops_balance=after["balance"], loops_violation=after["violation"], stored_balance=_stored_balance(case.S, kept, rxn),
                      loops_largest=float(np.abs(v).max()), reactions=len(rxn), history=r.history)
        failed = r.failed + dg.judge_remade(checks)
        if r.failed or not set(failed) <= {"loops_ess", "loops_rhat"} or not failed:
            break
    ess, rhat = _by_reaction(problem, r.basis, r.ess), _by_reaction(problem, r.basis, r.rhat)
    ess[J], rhat[J] = np.nan, np.nan
    ess[J[used]], rhat[J[used]] = e, h
    return dict(v=kept, rxn=rxn, v_uniform=v_uniform, rxn_uniform=rxn_uniform, checks=checks, failed=failed,
                summary=dg.summary(case.ids, v, ess, rhat, in_loop))


def _under_a_cap(case, problem, draws: int, seed: int, threads: int, cap) -> dict[str, Any]:
    from . import diagnostics as dg
    from .budget import flux_weights, sample_capped
    from .loops import loop_reactions

    exchange = case.network.reactions["exchange"].to_numpy()
    J = loop_reactions(case.S, case.lb, case.ub, exchange)
    r = sample_capped(problem, flux_weights(case.S, exchange, case.network.rows), float(cap), draws=draws, chains=CHAINS, seed=seed,
                      threads=threads)
    kept, rxn = _stored(r.v)
    checks = dict(r.checks, draws=draws, loop_reactions=len(J), stored_balance=_stored_balance(case.S, kept, rxn), reactions=len(rxn),
                  history=r.history)
    return dict(v=kept, rxn=rxn, v_uniform=np.zeros((draws, 0), np.float32), rxn_uniform=np.zeros(0, np.int32), checks=checks, failed=r.failed,
                summary=dg.summary(case.ids, r.v, _by_reaction(problem, r.basis, r.ess), _by_reaction(problem, r.basis, r.rhat),
                                   np.isin(np.arange(case.S.shape[1]), J)))
