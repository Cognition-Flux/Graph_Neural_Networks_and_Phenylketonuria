"""Coupling constraints added lazily.

When the whole-body objective is bounded (v_Whole ∈ [w_lo, w_hi]) rather than fixed, the coupling rows are first
replaced by their loosest bounds over the interval (a relaxation, `coupling_bounds`). The LP is solved, the coupling
rows the solution violates are added, and the LP is re-solved with dual simplex from the previous basis, until no row
is violated. The final solution satisfies every coupling row, so it is optimal for the fully coupled LP.
"""

from __future__ import annotations

import numpy as np

from ..io.matlab import CbModel
from .container import LP, coupling_bounds, from_model, sense_to_bounds, violated_coupling_rows
from .solvers import Solution, session


def lazy_coupled_lp(model: CbModel, whole: str, w_lo: float, w_hi: float, threshold: float = 100.0) -> tuple[LP, dict]:
    """The relaxed LP (coupling as bounds over [w_lo, w_hi], multi-entry coupling rows kept) and its bookkeeping."""
    cb = coupling_bounds(model, whole, w_lo, w_hi, threshold)
    if len(cb.infeasible_rows):
        raise ValueError(f"{len(cb.infeasible_rows)} coupling rows are infeasible for v_Whole in [{w_lo}, {w_hi}]")
    lp = from_model(model, coupling="none")
    n = model.n_rxns
    lp.col_lb[:n], lp.col_ub[:n] = cb.lb, cb.ub
    w = model.rxn(whole)
    lp.col_lb[w], lp.col_ub[w] = max(lp.col_lb[w], w_lo), min(lp.col_ub[w], w_hi)
    if len(cb.keep_rows):
        lo, hi = sense_to_bounds(model.d[cb.keep_rows], model.dsense[cb.keep_rows])
        lp.add_rows(model.C[cb.keep_rows], lo, hi, [model.ctrs[i] for i in cb.keep_rows])
    lp.info.update(coupling="lazy", n_targets=len(cb.a), bounds_tightened=cb.n_bounds_tightened,
                   kept_rows=len(cb.keep_rows))
    return lp, {"added": set(cb.keep_rows.tolist())}


def solve_lazy(model: CbModel, lp: LP, book: dict, solver: str = "highs", tol: float = 1e-6,
               max_rounds: int = 100, **opts) -> tuple[Solution, dict]:
    """Solve a relaxed LP from `lazy_coupled_lp` (objective and extra rows as the analysis set them), adding the
    violated coupling rows until none is left."""
    sess = session(lp, solver, tol=tol, **opts)
    seconds, rounds, added = 0.0, 0, 0
    while True:
        sol = sess.solve()
        seconds += sol.seconds
        if not sol.ok:
            break
        viol = np.array([r for r in violated_coupling_rows(model, sol.x, tol=tol) if r not in book["added"]], int)
        if not len(viol) or rounds >= max_rounds:
            break
        lo, hi = sense_to_bounds(model.d[viol], model.dsense[viol])
        if rounds == 0:
            sess.use_simplex()
        sess.add_rows(model.C[viol], lo, hi, [model.ctrs[i] for i in viol])
        book["added"].update(viol.tolist())
        rounds += 1
        added += len(viol)
    sol.seconds = seconds
    return sol, {"rounds": rounds, "rows_added": added, "rows_total": sess.lp.n_rows, "seconds": seconds,
                 "unresolved": int(len(viol)) if sol.ok else None}


def solve_growth(model: CbModel, whole: str, w_lo: float, w_hi: float, guess: float | None = None,
                 margin: float = 0.005, solver: str = "highs", tol: float = 1e-6, **opts) -> tuple[Solution, dict]:
    """max v_Whole with lazy coupling and a trust region on v_Whole.

    Coupling bounds are derived for v_Whole ∈ [w_lo, h] with h = guess·(1 + margin), so they are nearly tight and
    few rows need adding. If the optimum stays below h, the trust-region bound is inactive and, the LP being convex,
    the point is optimal for v_Whole ∈ [w_lo, w_hi]; otherwise h grows and the solve repeats.
    """
    h = w_hi if guess is None else min(w_hi, guess * (1 + margin))
    rounds = []
    while True:
        lp, book = lazy_coupled_lp(model, whole, w_lo, h)
        sol, info = solve_lazy(model, lp, book, solver, tol, **opts)
        info["trust_region"] = h
        rounds.append(info)
        if not sol.ok:
            break
        w = sol.x[model.rxn(whole)]
        if w < h - 1e-9 * max(1.0, h) or h >= w_hi:
            break
        h = min(w_hi, h * (1 + 4 * margin))
    sol.seconds = sum(r.get("seconds", 0.0) for r in rounds) or sol.seconds
    return sol, {"solves": rounds, "trust_region": h}
