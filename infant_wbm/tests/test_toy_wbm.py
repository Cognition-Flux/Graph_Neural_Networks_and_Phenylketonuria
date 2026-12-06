"""A two-organ whole-body toy: every coupling form must give the same optimum, on both solvers.

Blood glucose feeds a liver and a muscle. Organ biomass reactions make dummy metabolites that only the whole-body
reaction consumes (liver through an intermediate, to exercise the chain search). Coupling constant c = 5 so that
coupling binds in the ATP-demand problem.

Hand-derived optima:
* max Whole with glucose uptake ≤ 3: Whole = 3 / 1.85 (liver 0.45·W glucose incl. ATP, muscle 1.4·W).
* Whole fixed at 1.5, max liver ATP demand: 2.25 = c · a_liver · W (coupling binds; 14.45 without coupling).
"""

import numpy as np
import pytest
import scipy.sparse as sp

from pku_wbm.io.matlab import CbModel
from pku_wbm.lp.container import coupling_bounds, from_model, proportionality
from pku_wbm.lp.lazy import lazy_coupled_lp, solve_growth, solve_lazy
from pku_wbm.lp.solvers import solve

C_CPL = 5.0
METS = ["glc[bc]", "Liver_glc[c]", "Liver_atp[c]", "Liver_dummy", "Muscle_glc[c]", "Muscle_dummy", "Liver_bm[c]"]
RXNS = ["EX_glc[bc]", "Liver_glc_t", "Liver_atp_syn", "Liver_atp_dm", "Liver_bio", "Liver_bm2dummy",
        "Muscle_glc_t", "Muscle_bio", "Whole", "Muscle_glc_dm"]
STOICH = {  # reaction: {metabolite: coefficient}
    "EX_glc[bc]": {"glc[bc]": 1},
    "Liver_glc_t": {"glc[bc]": -1, "Liver_glc[c]": 1},
    "Liver_atp_syn": {"Liver_glc[c]": -1, "Liver_atp[c]": 2},
    "Liver_atp_dm": {"Liver_atp[c]": -1},
    "Liver_bio": {"Liver_glc[c]": -1, "Liver_atp[c]": -1, "Liver_bm[c]": 1},
    "Liver_bm2dummy": {"Liver_bm[c]": -1, "Liver_dummy": 1},
    "Muscle_glc_t": {"glc[bc]": -1, "Muscle_glc[c]": 1},
    "Muscle_bio": {"Muscle_glc[c]": -2, "Muscle_dummy": 1},
    "Whole": {"Liver_dummy": -0.3, "Muscle_dummy": -0.7},
    "Muscle_glc_dm": {"Muscle_glc[c]": -1},
}
COUPLED = {"Liver_glc_t": "Liver_bio", "Liver_atp_syn": "Liver_bio", "Liver_atp_dm": "Liver_bio",
           "Muscle_glc_t": "Muscle_bio", "Muscle_glc_dm": "Muscle_bio"}


def toy(glc_uptake: float = 3.0, whole: tuple[float, float] = (1.0, 2.0), objective: str = "Whole") -> CbModel:
    mi = {m: i for i, m in enumerate(METS)}
    rows, cols, vals = [], [], []
    for j, r in enumerate(RXNS):
        for m, v in STOICH[r].items():
            rows.append(mi[m]); cols.append(j); vals.append(v)
    S = sp.csc_matrix((vals, (rows, cols)), shape=(len(METS), len(RXNS)))
    lb = np.zeros(len(RXNS)); ub = np.full(len(RXNS), 1000.0)
    ub[RXNS.index("EX_glc[bc]")] = glc_uptake
    lb[RXNS.index("Muscle_glc_t")] = -1000.0
    lb[RXNS.index("Whole")], ub[RXNS.index("Whole")] = whole
    crow, ccol, cval, dsense, ctrs = [], [], [], [], []
    for r, target in COUPLED.items():
        senses = ["L", "G"] if lb[RXNS.index(r)] < 0 else ["L"]
        for s in senses:
            k = len(dsense)
            crow += [k, k]; ccol += [RXNS.index(r), RXNS.index(target)]
            cval += [1.0, -C_CPL if s == "L" else C_CPL]
            dsense.append(s); ctrs.append(f"slack_{r}_{s}")
    C = sp.csr_matrix((cval, (crow, ccol)), shape=(len(dsense), len(RXNS)))
    c = np.zeros(len(RXNS)); c[RXNS.index(objective)] = 1.0
    return CbModel(id="toy", rxns=list(RXNS), mets=list(METS), S=S, lb=lb, ub=ub, c=c, b=np.zeros(len(METS)),
                   csense=np.array(["E"] * len(METS)), osense=-1, C=C, d=np.zeros(len(dsense)),
                   dsense=np.array(dsense), ctrs=ctrs)


def gurobi_available() -> bool:
    try:
        import gurobipy as gp
        gp.Env(params={"OutputFlag": 0}).dispose()
        return True
    except Exception:
        return False


SOLVERS = ["highs"] + (["gurobi"] if gurobi_available() else [])


def test_proportionality_follows_chains():
    m = toy()
    a = proportionality(m, m.rxn("Whole"), np.array([m.rxn("Liver_bio"), m.rxn("Muscle_bio")]))
    assert a == pytest.approx({m.rxn("Liver_bio"): 0.3, m.rxn("Muscle_bio"): 0.7})


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("form", ["rows", "lifted"])
def test_growth_all_forms(solver, form):
    m = toy()
    sol = solve(from_model(m, coupling=form, lift_to=2.0), solver)
    assert sol.ok and sol.objective == pytest.approx(3 / 1.85, rel=1e-7)


@pytest.mark.parametrize("solver", SOLVERS)
def test_growth_lazy(solver):
    m = toy()
    lp, book = lazy_coupled_lp(m, "Whole", 1.0, 2.0, threshold=1.0)
    sol, info = solve_lazy(m, lp, book, solver)
    assert sol.ok and sol.objective == pytest.approx(3 / 1.85, rel=1e-7)
    assert info["unresolved"] == 0


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("form", ["rows", "lifted", "bounds", "none"])
def test_fixed_whole_atp_demand(solver, form):
    m = toy(glc_uptake=10.0, whole=(1.5, 1.5), objective="Liver_atp_dm")
    if form == "bounds":
        cb = coupling_bounds(m, "Whole", 1.5, threshold=1.0)
        assert len(cb.keep_rows) == 0 and len(cb.infeasible_rows) == 0
        lp = from_model(m, coupling="none")
        lp.col_lb[:m.n_rxns], lp.col_ub[:m.n_rxns] = cb.lb, cb.ub
    else:
        lp = from_model(m, coupling=form, lift_to=2.0)
    sol = solve(lp, solver)
    assert sol.ok
    assert sol.objective == pytest.approx(14.45 if form == "none" else 2.25, rel=1e-7)


@pytest.mark.parametrize("solver", SOLVERS)
def test_min_norm_qp(solver):
    """Two-stage QP as in QPInfants: fix the growth optimum, then minimise ½‖v‖²."""
    m = toy()
    lp = from_model(m, coupling="rows")
    w = m.rxn("Whole")
    lp.col_lb[w] = lp.col_ub[w] = 3 / 1.85
    lp.obj[:] = 0.0
    lp.maximize = False
    lp.qdiag = np.ones(lp.n_cols)
    sol = solve(lp, solver, method="choose" if solver == "highs" else "barrier")
    assert sol.ok
    assert sol.x[w] == pytest.approx(3 / 1.85, rel=1e-6)
    assert sol.x[m.rxn("Muscle_glc_dm")] == pytest.approx(0.0, abs=1e-6)
    assert sol.violation["max_row_violation"] < 1e-6


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("guess", [1.0, 1.6, 1.9])
def test_growth_trust_region(solver, guess):
    """The trust region must find the optimum whether the guess is below, at or above it."""
    m = toy()
    sol, info = solve_growth(m, "Whole", 1.0, 2.0, guess=guess, margin=0.005)
    assert sol.ok and sol.objective == pytest.approx(3 / 1.85, rel=1e-7)


def _two_col_lp(rhs: float, lb1: float):
    from pku_wbm.lp.container import LP
    return LP(A=sp.csr_matrix(np.array([[1.0, 1.0]])), row_lb=np.array([rhs]), row_ub=np.array([rhs]),
              col_lb=np.array([0.0, lb1]), col_ub=np.array([1e6, 1e6]), obj=np.array([1.0, 0.0]), maximize=True)


@pytest.mark.parametrize("method", ["simplex", "ipm"])
def test_highs_inf_bound_exact(method):
    """±1e6 bounds dropped for HiGHS: an interior optimum is unchanged; an optimum at a dropped bound (here the
    relaxation is unbounded) gets its bounds back and is re-solved."""
    sol = solve(_two_col_lp(5.0, 1.0), "highs", method=method, inf_bound=1e6)
    assert sol.ok and np.isclose(sol.objective, 4.0) and sol.retries == 0
    lp = _two_col_lp(5.0, -1e6)  # max x0 with x0 + x1 = 5, x1 >= -1e6: x0 = 1e6 + 5 is cut by x0 <= 1e6
    sol = solve(lp, "highs", method=method, inf_bound=1e6)
    assert sol.ok and np.isclose(sol.objective, 1e6) and sol.retries >= 1
    assert sol.violation["max_col_violation"] <= 1e-6


def test_highs_infeasible_is_rechecked_with_bounds():
    """An infeasible verdict reached without the ±1e6 bounds is re-checked with them (one cold retry)."""
    lp = _two_col_lp(5.0, 1.0)
    lp.col_lb[0], lp.col_ub[0] = 7.0, 1e6      # x0 + x1 = 5 with x0 >= 7 and x1 >= 1: infeasible
    sol = solve(lp, "highs", method="simplex", inf_bound=1e6)
    assert sol.status == "infeasible" and sol.retries == 1
