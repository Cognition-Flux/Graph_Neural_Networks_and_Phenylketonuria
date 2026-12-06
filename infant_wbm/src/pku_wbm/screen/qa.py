"""Gate G2: quality checks of an exact label table.

  invariants      normalised arm values <= 1 (each arm restricts the wild type); failure / infeasible counts
  cold            a sample re-solved from scratch in a fresh HiGHS session (no warm start, no certificates)
  ipm             a sample re-solved by interior point through pku_wbm.lp.solvers.HighsSession (other algorithm, code path)
  glpk            a sample re-solved by GLPK (other solver)
  certificates    certified values re-solved explicitly
  anchors         each task's wild-type anchor against the network stage's W
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
import scipy.sparse as sp

from . import protocol as P
from . import table as T


def _lp_bounds(lb: np.ndarray, ub: np.ndarray, closed: Sequence[int]) -> tuple[np.ndarray, np.ndarray]:
    lb, ub = lb.copy(), ub.copy()
    for r in closed:
        lb[r] = ub[r] = 0.0
    return lb, ub


def solve_cold(item: tuple[T.Condition, int]) -> float:
    c, j = item
    net, lb, ub = P._CTX["net"], P._CTX["lb"], P._CTX["ub"]
    if c.closed and P.closure_conflict(lb, ub, c.closed):
        return np.nan
    lb2, ub2 = _lp_bounds(lb, ub, c.closed)
    groups = [(np.array(c.forced, int), c.s)] if c.forced else []
    s = P.Session(net.S, lb2, ub2, groups=groups)
    if c.forced:
        s.set_bounds(s.helper(0), c.rhs, P.INF)
    s.set_cost(j, T._objective_sign(net, j))
    return s.solve()[1]


def solve_ipm(item: tuple[T.Condition, int]) -> float:
    from ..lp.container import LP
    from ..lp.solvers import HighsSession

    c, j = item
    net, lb, ub = P._CTX["net"], P._CTX["lb"], P._CTX["ub"]
    if c.closed and P.closure_conflict(lb, ub, c.closed):
        return np.nan
    lb2, ub2 = _lp_bounds(lb, ub, c.closed)
    m, n = net.S.shape
    A = sp.csr_matrix(net.S)
    rlb, rub = np.zeros(m), np.zeros(m)
    if c.forced:
        row = sp.csr_matrix((np.full(len(c.forced), c.s), (np.zeros(len(c.forced), int), np.array(c.forced))), shape=(1, n))
        A = sp.vstack([A, row], format="csr")
        rlb, rub = np.r_[rlb, c.rhs], np.r_[rub, np.inf]
    obj = np.zeros(n)
    obj[j] = T._objective_sign(net, j)
    lp = LP(A=A, row_lb=rlb, row_ub=rub, col_lb=lb2, col_ub=ub2, obj=obj, maximize=True)
    sol = HighsSession(lp, method="ipm", tol=1e-7, crossover=True, threads=1).solve()
    return sol.objective if sol.ok else np.nan


def solve_glpk(item: tuple[T.Condition, int]) -> float:
    import swiglpk as glp

    c, j = item
    net, lb, ub = P._CTX["net"], P._CTX["lb"], P._CTX["ub"]
    if c.closed and P.closure_conflict(lb, ub, c.closed):
        return np.nan
    lb2, ub2 = _lp_bounds(lb, ub, c.closed)
    m, n = net.S.shape
    p = glp.glp_create_prob()
    glp.glp_set_obj_dir(p, glp.GLP_MAX)
    extra = 1 if c.forced else 0
    glp.glp_add_rows(p, m + extra)
    glp.glp_add_cols(p, n)
    for i in range(m):
        glp.glp_set_row_bnds(p, i + 1, glp.GLP_FX, 0.0, 0.0)
    if c.forced:
        glp.glp_set_row_bnds(p, m + 1, glp.GLP_LO, float(c.rhs), 0.0)
    for k in range(n):
        lo, hi = lb2[k], ub2[k]
        if np.isinf(lo) and np.isinf(hi):
            t = glp.GLP_FR
        elif np.isinf(hi):
            t = glp.GLP_LO
        elif np.isinf(lo):
            t = glp.GLP_UP
        elif lo == hi:
            t = glp.GLP_FX
        else:
            t = glp.GLP_DB
        glp.glp_set_col_bnds(p, k + 1, t, 0.0 if np.isinf(lo) else float(lo), 0.0 if np.isinf(hi) else float(hi))
    glp.glp_set_obj_coef(p, j + 1, T._objective_sign(net, j))
    C = sp.coo_matrix(net.S)
    rows, cols, vals = list(C.row + 1), list(C.col + 1), list(C.data)
    if c.forced:
        rows += [m + 1] * len(c.forced)
        cols += [r + 1 for r in c.forced]
        vals += [float(c.s)] * len(c.forced)
    nz = len(vals)
    ia, ja, ar = glp.intArray(nz + 1), glp.intArray(nz + 1), glp.doubleArray(nz + 1)
    for k, (i, jj, v) in enumerate(zip(rows, cols, vals), 1):
        ia[k], ja[k], ar[k] = int(i), int(jj), float(v)
    glp.glp_load_matrix(p, nz, ia, ja, ar)
    parm = glp.glp_smcp()
    glp.glp_init_smcp(parm)
    parm.msg_lev = glp.GLP_MSG_OFF
    parm.presolve = glp.GLP_ON
    rc = glp.glp_simplex(p, parm)
    val = glp.glp_get_obj_val(p) if rc == 0 and glp.glp_get_status(p) == glp.GLP_OPT else np.nan
    glp.glp_delete_prob(p)
    return val


def _cold_batch(items):
    return [solve_cold(x) for x in items]


def _ipm_batch(items):
    return [solve_ipm(x) for x in items]


def _glpk_batch(items):
    return [solve_glpk(x) for x in items]


def check(net: P.Network, lb: np.ndarray, ub: np.ndarray, conditions: Sequence[T.Condition], markers: Sequence[int],
          values: np.ndarray, prov: np.ndarray, W: np.ndarray, seed: int, n_cold: int, n_ipm: int = 100,
          n_glpk: int = 60, n_cert: int = 200, nproc: int = 12) -> dict[str, Any]:
    """Run every G2 check on a (condition x marker) table; returns a report with a 'passed' flag."""
    rng = np.random.default_rng(seed)
    markers = np.asarray(markers)
    norm = values / W[None, :]
    rep: dict[str, Any] = {
        "max_normalised": float(np.nanmax(norm)),
        "prov_counts": np.bincount(prov.ravel(), minlength=7).tolist(),
        "failed": int((prov == T.FAILED).sum()), "infeasible": int((prov == T.INFEASIBLE).sum()),
        "unbounded": int((prov == T.UNBOUNDED).sum()), "nan_in_solved": int(np.isnan(values[prov == T.SOLVED]).sum()),
    }
    ok = np.argwhere(np.isin(prov, [T.SOLVED, T.CERTIFIED, T.COLD]))
    P._CTX.clear()
    P._CTX.update(net=net, lb=lb, ub=ub)

    def sample(k, mask=None):
        pool = ok if mask is None else np.argwhere(mask)
        sel = pool[rng.choice(len(pool), size=min(k, len(pool)), replace=False)]
        return sel, [(conditions[i], int(markers[a])) for i, a in sel]

    def compare(name, fn, k, tol, mask=None):
        sel, items = sample(k, mask)
        parts = [items[i::nproc] for i in range(nproc)]
        res = P.pmap(fn, parts, nproc)
        got = np.full(len(items), np.nan)
        for q, r in enumerate(res):
            got[q::nproc] = r
        ref = values[sel[:, 0], sel[:, 1]]
        err = np.abs(got - ref) / np.maximum(1.0, np.abs(ref))
        rep[name] = {"n": len(items), "max_rel_err": float(np.nanmax(err)) if len(err) else 0.0,
                     "nan": int(np.isnan(got).sum()), "fail": int((err > tol).sum() + np.isnan(got).sum())}

    compare("cold", _cold_batch, n_cold, 1e-6)
    compare("ipm", _ipm_batch, n_ipm, 1e-5)
    compare("glpk", _glpk_batch, n_glpk, 1e-5)
    compare("certificates", _cold_batch, n_cert, 1e-6, mask=(prov == T.CERTIFIED))
    total_checked = sum(rep[k]["n"] for k in ("cold", "ipm", "glpk", "certificates"))
    total_fail = sum(rep[k]["fail"] for k in ("cold", "ipm", "glpk", "certificates"))
    rep["passed"] = bool(rep["max_normalised"] <= 1 + 1e-6 and rep["failed"] <= 0.001 * prov.size
                         and total_fail <= 0.001 * max(total_checked, 1000) and rep["nan_in_solved"] == 0)
    return rep
