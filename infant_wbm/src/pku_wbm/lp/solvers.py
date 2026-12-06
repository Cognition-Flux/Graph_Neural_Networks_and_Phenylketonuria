"""Solver sessions for `LP`: HiGHS (highspy) and Gurobi (gurobipy).

A session keeps the solver's model alive so that analyses can change bounds, objectives and add rows between solves
and profit from warm starts (IEM loops, lazy coupling rows). Status codes are mapped to one vocabulary:

    optimal | infeasible | unbounded | infeasible_or_unbounded | time_limit | numerical | other

Tolerances default to 1e-6, the value the authors used with CPLEX/Gurobi in the COBRA Toolbox.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from .container import LP

INF = np.inf


@dataclass
class Solution:
    status: str
    objective: float | None
    x: np.ndarray | None
    row_dual: np.ndarray | None = None
    col_dual: np.ndarray | None = None
    seconds: float = 0.0
    solver: str = ""
    method: str = ""
    raw_status: str = ""
    retries: int = 0
    violation: dict = field(default_factory=dict)
    info: dict = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return self.status == "optimal"


def solve(lp: LP, solver: str = "highs", **opts) -> Solution:
    """One-shot solve."""
    return session(lp, solver, **opts).solve()


def session(lp: LP, solver: str = "highs", **opts):
    if solver == "highs":
        return HighsSession(lp, **opts)
    if solver == "gurobi":
        return GurobiSession(lp, **opts)
    raise ValueError(f"unknown solver {solver!r}")


# ---------------------------------------------------------------- HiGHS

_HIGHS_STATUS = {
    "Optimal": "optimal", "Infeasible": "infeasible", "Unbounded": "unbounded",
    "Primal infeasible or unbounded": "infeasible_or_unbounded", "Time limit reached": "time_limit",
}


class HighsSession:
    """method: 'ipm' (IPX; crossover on by default), 'simplex' (dual), 'primal' (primal simplex), 'pdlp', 'choose'. QPs use HiGHS's active-set solver.

    inf_bound: column bounds with |b| ≥ inf_bound (COBRA's ±1e6 "no bound") are passed to HiGHS as infinite. In an
    infant day model that removes ~100k boxed bounds, and dual simplex on the PKU knockout LP drops from > 35 min to
    ~5 min. Exact: after each solve, columns that reach a dropped bound get it back and the LP is re-solved from the
    current basis, so the final point satisfies every original bound and is optimal for the original LP (it is optimal
    for a relaxation of it).
    """

    def __init__(self, lp: LP, method: str = "ipm", tol: float = 1e-6, crossover: bool = True,
                 threads: int | None = None, time_limit: float | None = None, presolve: bool = True,
                 log: bool = False, inf_bound: float | None = None):
        import highspy

        self.hs = highspy
        self.lp = lp
        self.method = method
        h = self.h = highspy.Highs()
        h.setOptionValue("output_flag", bool(log))
        h.setOptionValue("solver", "simplex" if method == "primal" else method)
        if method == "primal":
            h.setOptionValue("simplex_strategy", 4)  # primal simplex (the default "simplex" is dual)
        h.setOptionValue("primal_feasibility_tolerance", tol)
        h.setOptionValue("dual_feasibility_tolerance", tol)
        h.setOptionValue("ipm_optimality_tolerance", min(tol, 1e-8))
        h.setOptionValue("run_crossover", "on" if crossover else "off")
        h.setOptionValue("presolve", "on" if presolve else "off")
        if threads:
            h.setOptionValue("threads", int(threads))
        if time_limit:
            h.setOptionValue("time_limit", float(time_limit))
        A = lp.A.tocsc()
        m = highspy.HighsLp()
        m.num_col_, m.num_row_ = lp.n_cols, lp.n_rows
        m.col_cost_ = lp.obj.astype(float)
        self.inf_bound = inf_bound
        self._drop_lb = np.zeros(lp.n_cols, bool)
        self._drop_ub = np.zeros(lp.n_cols, bool)
        if inf_bound is not None:
            self._drop_lb = lp.col_lb <= -inf_bound
            self._drop_ub = lp.col_ub >= inf_bound
        m.col_lower_ = np.where(self._drop_lb, -INF, lp.col_lb).astype(float)
        m.col_upper_ = np.where(self._drop_ub, INF, lp.col_ub).astype(float)
        m.row_lower_, m.row_upper_ = lp.row_lb.astype(float), lp.row_ub.astype(float)
        m.sense_ = highspy.ObjSense.kMaximize if lp.maximize else highspy.ObjSense.kMinimize
        m.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        m.a_matrix_.start_ = A.indptr.astype(np.int32)
        m.a_matrix_.index_ = A.indices.astype(np.int32)
        m.a_matrix_.value_ = A.data.astype(float)
        h.passModel(m)
        if lp.qdiag is not None:
            self._pass_hessian(lp.qdiag)

    def _pass_hessian(self, qdiag: np.ndarray) -> None:
        if self.lp.maximize:
            raise ValueError("QPs are solved as minimisation")
        nz = np.flatnonzero(qdiag)
        start = np.searchsorted(nz, np.arange(len(qdiag) + 1)).astype(np.int32)
        self.h.passHessian(len(qdiag), len(nz), self.hs.HessianFormat.kTriangular, start, nz.astype(np.int32),
                           qdiag[nz].astype(float))

    def use_simplex(self) -> None:
        """Re-solves after small changes are fastest with dual simplex from the current basis."""
        self.h.setOptionValue("solver", "simplex")
        self.method = "simplex"

    def get_basis(self):
        return self.h.getBasis()

    def set_basis(self, basis) -> bool:
        """Start the next solve from another session's basis (same rows and columns). True if HiGHS accepted it."""
        return self.h.setBasis(basis) == self.hs.HighsStatus.kOk

    # -- modifications (warm start is kept by HiGHS)
    def set_col_bounds(self, idx, lb, ub) -> None:
        idx = np.atleast_1d(np.asarray(idx, dtype=np.int32))
        lb = np.broadcast_to(np.asarray(lb, float), idx.shape).copy()
        ub = np.broadcast_to(np.asarray(ub, float), idx.shape).copy()
        self.lp.col_lb[idx], self.lp.col_ub[idx] = lb, ub
        if self.inf_bound is not None:
            self._drop_lb[idx] = lb <= -self.inf_bound
            self._drop_ub[idx] = ub >= self.inf_bound
            lb = np.where(self._drop_lb[idx], -INF, lb)
            ub = np.where(self._drop_ub[idx], INF, ub)
        self.h.changeColsBounds(len(idx), idx, lb, ub)

    def set_objective(self, obj: np.ndarray, maximize: bool) -> None:
        idx = np.arange(len(obj), dtype=np.int32)
        self.h.changeColsCost(len(obj), idx, np.asarray(obj, float))
        self.h.changeObjectiveSense(self.hs.ObjSense.kMaximize if maximize else self.hs.ObjSense.kMinimize)
        self.lp.obj, self.lp.maximize = np.asarray(obj, float).copy(), maximize

    def add_rows(self, A_new: sp.spmatrix, lb, ub, names=None) -> None:
        A_new = sp.csr_matrix(A_new, shape=(A_new.shape[0], self.lp.n_cols))
        lb = np.broadcast_to(np.asarray(lb, float), A_new.shape[0]).copy()
        ub = np.broadcast_to(np.asarray(ub, float), A_new.shape[0]).copy()
        self.h.addRows(A_new.shape[0], lb, ub, A_new.nnz, A_new.indptr[:-1].astype(np.int32),
                       A_new.indices.astype(np.int32), A_new.data.astype(float))
        self.lp.add_rows(A_new, lb, ub, names)

    def add_cols(self, A_cols: sp.spmatrix, lb, ub, obj) -> None:
        A_cols = sp.csc_matrix(A_cols, shape=(self.lp.n_rows, A_cols.shape[1]))
        k = A_cols.shape[1]
        lb = np.broadcast_to(np.asarray(lb, float), k).copy()
        ub = np.broadcast_to(np.asarray(ub, float), k).copy()
        obj = np.broadcast_to(np.asarray(obj, float), k).copy()
        self.h.addCols(k, obj, lb, ub, A_cols.nnz, A_cols.indptr[:-1].astype(np.int32),
                       A_cols.indices.astype(np.int32), A_cols.data.astype(float))
        self.lp.add_cols(A_cols, lb, ub, obj)
        self._drop_lb = np.concatenate([self._drop_lb, np.zeros(k, bool)])
        self._drop_ub = np.concatenate([self._drop_ub, np.zeros(k, bool)])

    def solve(self) -> Solution:
        t = time.time()
        retries = 0
        ms_ = self.hs.HighsModelStatus
        while True:
            self.h.run()
            if self.inf_bound is None:
                break
            ms = self.h.getModelStatus()
            if ms in (ms_.kUnbounded, ms_.kUnboundedOrInfeasible):  # the relaxation may be unbounded: restore all
                hit = np.flatnonzero(self._drop_lb | self._drop_ub)
            elif ms == ms_.kInfeasible:
                # A relaxation cannot be infeasible unless the LP is, but without these bounds HiGHS has called a
                # feasible LP infeasible (male day-1 growth LP, discrepancy register D6): restore all of them and
                # solve again from scratch (with presolve), so "infeasible" is only reported for the LP as given.
                hit = np.flatnonzero(self._drop_lb | self._drop_ub)
            elif ms == ms_.kOptimal:
                x = np.asarray(self.h.getSolution().col_value)
                lim = self.inf_bound * (1 - 1e-9)
                hit = np.flatnonzero((self._drop_lb & (x <= -lim)) | (self._drop_ub & (x >= lim)))
            else:
                break
            if not len(hit):
                break
            # give these columns their bounds back and solve again from scratch: on the day models a cold solve
            # (with presolve) takes about a minute, a warm re-solve 5-40 min (discrepancy register D5)
            self._drop_lb[hit] = self._drop_ub[hit] = False
            self.h.changeColsBounds(len(hit), hit.astype(np.int32), self.lp.col_lb[hit].astype(float),
                                    self.lp.col_ub[hit].astype(float))
            self.h.clearSolver()
            retries += 1
        secs = time.time() - t
        raw = self.h.modelStatusToString(self.h.getModelStatus())
        status = _HIGHS_STATUS.get(raw, "numerical" if raw in ("Unknown", "Solve error") else "other")
        sol = Solution(status=status, objective=None, x=None, seconds=secs, solver="highs", method=self.method,
                       raw_status=raw, retries=retries)
        if status == "optimal":
            s = self.h.getSolution()
            sol.x = np.asarray(s.col_value)
            sol.row_dual = np.asarray(s.row_dual)
            sol.col_dual = np.asarray(s.col_dual)
            sol.objective = float(self.h.getInfo().objective_function_value)
            sol.violation = self.lp.violation(sol.x)
        return sol


# ---------------------------------------------------------------- Gurobi

_GRB_STATUS = {2: "optimal", 3: "infeasible", 4: "infeasible_or_unbounded", 5: "unbounded", 9: "time_limit",
               12: "numerical", 13: "numerical"}
_GRB_METHOD = {"auto": -1, "primal": 0, "dual": 1, "barrier": 2, "concurrent": 3, "deterministic_concurrent": 4,
               "pdhg": 6}


class GurobiSession:
    """method: 'barrier' (default; crossover on), 'dual', 'primal', 'concurrent', 'pdhg' (Gurobi 12+ first-order).

    Numerical trouble (status NUMERIC or SUBOPTIMAL) triggers one retry with NumericFocus 2 and ScaleFlag 2.
    """

    def __init__(self, lp: LP, method: str = "barrier", tol: float = 1e-6, crossover: bool = True,
                 threads: int | None = None, time_limit: float | None = None, numeric_focus: int = 1,
                 presolve: bool = True, log: bool = False, env=None, inf_bound: float | None = None):
        import gurobipy as gp

        self.gp = gp
        self.lp = lp
        self.method = method
        self.env = env or gp.Env(params={"OutputFlag": int(bool(log))})
        m = self.m = gp.Model(env=self.env)
        p = m.Params
        p.Method = _GRB_METHOD[method]
        p.FeasibilityTol = tol
        p.OptimalityTol = tol
        p.NumericFocus = numeric_focus
        if not crossover:
            p.Crossover = 0
        if not presolve:
            p.Presolve = 0
        if threads:
            p.Threads = int(threads)
        if time_limit:
            p.TimeLimit = float(time_limit)
        self.x = m.addMVar(lp.n_cols, lb=lp.col_lb, ub=lp.col_ub, obj=lp.obj)
        m.ModelSense = gp.GRB.MAXIMIZE if lp.maximize else gp.GRB.MINIMIZE
        self.constrs: list = []  # (LP row indices, MConstr)
        self._add_rows(lp.A, lp.row_lb, lp.row_ub, offset=0)
        if lp.qdiag is not None:
            self._set_qp(lp.qdiag, lp.obj)

    def _add_rows(self, A: sp.spmatrix, lb: np.ndarray, ub: np.ndarray, offset: int) -> None:
        """Equality, ≤, ≥ rows directly; a ranged row becomes one ≤ and one ≥ row."""
        A = sp.csr_matrix(A)
        eq = lb == ub
        le = ~eq & np.isfinite(ub)
        ge = ~eq & np.isfinite(lb)
        for mask, sense, rhs in ((eq, "=", ub), (le, "<", ub), (ge, ">", lb)):
            idx = np.flatnonzero(mask)
            if len(idx):
                self.constrs.append((idx + offset, self.m.addMConstr(A[idx], self.x, sense, rhs[idx])))

    def _set_qp(self, qdiag: np.ndarray, obj: np.ndarray) -> None:
        if self.lp.maximize:
            raise ValueError("QPs are solved as minimisation")
        Q = sp.diags(qdiag / 2.0, format="csr")  # Gurobi minimises xᵀQx + cᵀx
        self.m.setMObjective(Q, np.asarray(obj, float), 0.0, sense=self.gp.GRB.MINIMIZE)

    def use_simplex(self) -> None:
        self.m.Params.Method = 1
        self.method = "dual"

    def get_basis(self):
        return None  # Gurobi warm-starts within a model; bases are not passed between sessions here

    def set_basis(self, basis) -> bool:
        return False

    def set_col_bounds(self, idx, lb, ub) -> None:
        idx = np.atleast_1d(np.asarray(idx, dtype=np.int64))
        lb = np.broadcast_to(np.asarray(lb, float), idx.shape).copy()
        ub = np.broadcast_to(np.asarray(ub, float), idx.shape).copy()
        self.x[idx].LB, self.x[idx].UB = lb, ub
        self.lp.col_lb[idx], self.lp.col_ub[idx] = lb, ub

    def set_objective(self, obj: np.ndarray, maximize: bool) -> None:
        self.x.Obj = np.asarray(obj, float)
        self.m.ModelSense = self.gp.GRB.MAXIMIZE if maximize else self.gp.GRB.MINIMIZE
        self.lp.obj, self.lp.maximize = np.asarray(obj, float).copy(), maximize

    def add_rows(self, A_new: sp.spmatrix, lb, ub, names=None) -> None:
        A_new = sp.csr_matrix(A_new, shape=(A_new.shape[0], self.lp.n_cols))
        lb = np.broadcast_to(np.asarray(lb, float), A_new.shape[0]).copy()
        ub = np.broadcast_to(np.asarray(ub, float), A_new.shape[0]).copy()
        self.lp.add_rows(A_new, lb, ub, names)
        self._add_rows(A_new, lb, ub, offset=self.lp.n_rows - A_new.shape[0])

    def solve(self) -> Solution:
        t = time.time()
        self.m.optimize()
        retries = 0
        if self.m.Status in (12, 13):  # NUMERIC, SUBOPTIMAL
            retries = 1
            self.m.Params.NumericFocus = 2
            self.m.Params.ScaleFlag = 2
            self.m.reset()
            self.m.optimize()
        secs = time.time() - t
        status = _GRB_STATUS.get(self.m.Status, "other")
        sol = Solution(status=status, objective=None, x=None, seconds=secs, solver="gurobi", method=self.method,
                       raw_status=str(self.m.Status), retries=retries)
        if status == "optimal":
            sol.x = np.asarray(self.x.X)
            sol.objective = float(self.m.ObjVal)
            if not self.m.IsMIP:
                sol.col_dual = np.asarray(self.x.RC)
                sol.row_dual = np.zeros(self.lp.n_rows)
                for idx, c in self.constrs:
                    sol.row_dual[idx] += np.asarray(c.Pi)
            sol.violation = self.lp.violation(sol.x)
        return sol
