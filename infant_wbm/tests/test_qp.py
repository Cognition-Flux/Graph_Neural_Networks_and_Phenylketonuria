"""Min-norm QP backends agree on the two-organ toy (Whole fixed at the growth optimum, min ½‖v‖²)."""

import numpy as np
import pytest

from pku_wbm.lp.container import from_model
from pku_wbm.lp.qp import solve_qp

from test_toy_wbm import SOLVERS, toy


def qp_lp(form: str):
    m = toy()
    lp = from_model(m, coupling=form, lift_to=2.0)
    w = m.rxn("Whole")
    lp.col_lb[w] = lp.col_ub[w] = 3 / 1.85
    lp.obj[:] = 0.0
    lp.maximize = False
    lp.qdiag = np.ones(lp.n_cols)
    lp.qdiag[lp.n_rxn:] = 0.0  # lifting columns are not fluxes
    return m, lp


@pytest.mark.parametrize("form", ["rows", "lifted"])
def test_qp_backends_agree(form):
    m, lp = qp_lp(form)
    ref = solve_qp(lp, "highs")
    assert ref.ok
    for solver in ["piqp", "clarabel"] + [s for s in SOLVERS if s == "gurobi"]:
        sol = solve_qp(lp, solver)
        assert sol.ok, (solver, sol.raw_status)
        assert np.allclose(sol.x[:m.n_rxns], ref.x[:m.n_rxns], atol=1e-6), solver
        assert sol.violation["max_row_violation"] < 1e-6


def test_qp_bounds_form_matches_rows():
    """With v_Whole fixed, coupling as exact bounds gives the same min-norm point as coupling rows."""
    from pku_wbm.lp.container import from_model_fixed_whole
    m, lp_rows = qp_lp("rows")
    lp_b = from_model_fixed_whole(m, "Whole", 3 / 1.85, threshold=1.0)
    lp_b.obj[:] = 0.0
    lp_b.maximize = False
    lp_b.qdiag = np.ones(lp_b.n_cols)
    a, b = solve_qp(lp_rows, "highs"), solve_qp(lp_b, "clarabel")
    assert a.ok and b.ok
    assert np.allclose(a.x[:m.n_rxns], b.x[:m.n_rxns], atol=1e-6)


@pytest.mark.parametrize("solver", ["piqp", "clarabel"])
def test_fixed_columns_stay_exact(solver):
    """Columns with lb = ub are substituted out, so v_Whole comes back exactly at its fixed value."""
    m, lp = qp_lp("rows")
    w = m.rxn("Whole")
    sol = solve_qp(lp, solver)
    assert sol.ok
    assert sol.x[w] == 3 / 1.85
    assert np.isclose(sol.objective, solve_qp(lp, solver, eliminate_fixed=False).objective, rtol=1e-6)


@pytest.mark.parametrize("form", ["rows", "lifted"])
def test_polish_reaches_exact_optimum(form):
    """The active-set polish turns Clarabel's interior point into the exact optimum (HiGHS active-set QP)."""
    m, lp = qp_lp(form)
    lp.qdiag[:] = 1.0  # polish needs a positive diagonal; lifting columns then carry a (tiny) cost as well
    ref = solve_qp(lp, "highs")
    sol = solve_qp(lp, "clarabel", eps=1e-6, polish_solution=True)
    assert sol.ok and sol.raw_status.endswith("polished"), sol.raw_status
    assert np.allclose(sol.x, ref.x, atol=1e-9, rtol=1e-9)
    assert sol.violation["max_row_violation"] < 1e-9 and sol.violation["max_col_violation"] < 1e-12


def test_polish_from_point_guess():
    """Without duals (guess from the point), a rough start still converges to the exact optimum."""
    from pku_wbm.lp.qp import polish
    m, lp = qp_lp("rows")
    ref = solve_qp(lp, "highs")
    rough = ref.x + 1e-3 * np.random.default_rng(0).standard_normal(lp.n_cols)
    x, info = polish(lp, rough, tol_active=1e-2)
    assert x is not None, info
    assert np.allclose(x, ref.x, atol=1e-9)
