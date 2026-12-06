"""Convex QPs with a diagonal Hessian on an `LP`: min ½ xᵀ diag(qdiag) x + objᵀ x over the LP's rows and bounds.

This is the min-norm flux step of QPInfants (v_Whole fixed, then min ‖v‖²; the solution is unique).

Backends:

* gurobi    barrier, through `GurobiSession` (needs a licence that covers the model size)
* piqp      PIQP sparse proximal interior point: A x = b, h_l ≤ G x ≤ h_u, box bounds handled natively
* clarabel  Clarabel interior point: equalities in a zero cone; inequalities and finite bounds in the nonnegative cone
* highs     HiGHS's active-set QP solver (fine for small problems; the pip build has no interior-point QP solver)

COBRA models write "no bound" as ±1e6 (26k lower and 77k upper bounds in an infant day model). Interior-point
methods treat such bounds as real and their scaling collapses, so bounds with |b| ≥ `inf_bound` are dropped for the
solve. That is exact when the solution stays strictly inside them (a relaxation's optimum that is feasible for the
original problem is optimal for it), which is checked afterwards: a solution reaching a dropped bound is reported
as status "other" with raw_status "dropped bound reached".

Columns with lb = ub (v_Whole in QPInfants, and every reaction a day model closes) are substituted out before an
interior-point solve: an equality written as two inequalities leaves the method no interior, and the fixed value then
drifts by the solver's tolerance (v_Whole came back as 1.008883 instead of 1.0089).
"""

from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp

from .container import LP
from .solvers import Solution, session


def _rows(lp: LP):
    A = lp.A.tocsr()
    eq = lp.row_lb == lp.row_ub
    ineq = ~eq & (np.isfinite(lp.row_lb) | np.isfinite(lp.row_ub))
    return A, np.flatnonzero(eq), np.flatnonzero(ineq)


def _without_fixed(lp: LP, tol: float = 1e-9):
    """Substitute out columns with lb = ub and drop rows left empty. Returns (reduced LP, kept columns, kept rows,
    full-length x holding the fixed values, constant objective term), or None if an emptied row is violated."""
    fixed = np.isfinite(lp.col_lb) & (lp.col_lb == lp.col_ub)
    keep = np.flatnonzero(~fixed)
    x0 = np.zeros(lp.n_cols)
    x0[fixed] = lp.col_lb[fixed]
    A = lp.A.tocsc()
    shift = A[:, fixed] @ x0[fixed] if fixed.any() else np.zeros(lp.n_rows)
    Ak = A[:, keep].tocsr()
    lo, hi = lp.row_lb - shift, lp.row_ub - shift
    empty = np.diff(Ak.indptr) == 0
    if ((lo[empty] > tol * (1 + np.abs(lo[empty]))) | (hi[empty] < -tol * (1 + np.abs(hi[empty])))).any():
        return None
    rows = np.flatnonzero(~empty)
    q = lp.qdiag[fixed] if lp.qdiag is not None else 0.0
    const = float(lp.obj[fixed] @ x0[fixed] + 0.5 * np.sum(q * x0[fixed] ** 2))
    red = LP(A=Ak[rows], row_lb=lo[rows], row_ub=hi[rows], col_lb=lp.col_lb[keep], col_ub=lp.col_ub[keep],
             obj=lp.obj[keep], maximize=lp.maximize, n_rxn=0,
             qdiag=None if lp.qdiag is None else lp.qdiag[keep])
    return red, keep, rows, x0, const


def solve_qp(lp: LP, solver: str = "clarabel", eps: float = 1e-8, threads: int | None = None,
             time_limit: float | None = None, verbose: bool = False, max_iter: int = 500,
             inf_bound: float | None = 1e6, eliminate_fixed: bool = True, polish_solution: bool = False) -> Solution:
    if inf_bound is not None:
        full = lp
        lp = lp.copy()
        lp.col_lb[lp.col_lb <= -inf_bound] = -np.inf
        lp.col_ub[lp.col_ub >= inf_bound] = np.inf
        sol = solve_qp(lp, solver, eps, threads, time_limit, verbose, max_iter, inf_bound=None,
                       eliminate_fixed=eliminate_fixed, polish_solution=polish_solution)
        if sol.ok:
            dropped = (np.isinf(lp.col_lb) & np.isfinite(full.col_lb)) | (np.isinf(lp.col_ub) & np.isfinite(full.col_ub))
            if (np.abs(sol.x[dropped]) >= inf_bound * (1 - 1e-9)).any():
                sol.status, sol.raw_status = "other", "dropped bound reached"
            sol.violation = full.violation(sol.x)
        return sol
    if lp.qdiag is None:
        raise ValueError("lp.qdiag is not set")
    if lp.maximize:
        raise ValueError("QPs are solved as minimisation")
    if solver in ("gurobi", "highs"):
        opts = dict(time_limit=time_limit, log=verbose, **({"threads": threads} if threads else {}))
        return session(lp, solver, method="barrier" if solver == "gurobi" else "choose", **opts).solve()
    t0 = time.time()
    if eliminate_fixed:
        red = _without_fixed(lp)
        if red is None:
            return Solution(status="infeasible", objective=None, x=None, seconds=time.time() - t0, solver=solver,
                            method="ipm", raw_status="fixed columns violate a row")
        lp_red, keep, _, x_full, const = red
        sol = solve_qp(lp_red, solver, eps, threads, time_limit, verbose, max_iter, inf_bound=None,
                       eliminate_fixed=False, polish_solution=polish_solution)
        if sol.ok:
            x_full[keep] = sol.x
            sol.x = x_full
            sol.objective = sol.objective + const
            sol.violation = lp.violation(x_full)
        sol.seconds = time.time() - t0
        return sol
    A, eq, ineq = _rows(lp)
    P = sp.diags(lp.qdiag.astype(float), format="csc")
    c = lp.obj.astype(float)
    guess = None
    if solver == "piqp":
        import piqp
        s = piqp.SparseSolver()
        st = s.settings
        st.verbose = verbose
        st.eps_abs, st.eps_rel = eps, eps
        st.max_iter = max_iter
        if threads:
            st.num_threads = int(threads)
        s.setup(P, c, A[eq].tocsc(), lp.row_ub[eq].astype(float), A[ineq].tocsc(),
                lp.row_lb[ineq].astype(float), lp.row_ub[ineq].astype(float),
                lp.col_lb.astype(float), lp.col_ub.astype(float))
        status = s.solve()
        raw = str(status)
        ok = status == piqp.PIQP_SOLVED
        x = np.asarray(s.result.x) if ok else None
        obj = float(s.result.info.primal_obj) if ok else None
    elif solver == "clarabel":
        import clarabel
        blocks, rhs, cones = [], [], []
        if len(eq):
            blocks.append(A[eq]); rhs.append(lp.row_ub[eq]); cones.append(clarabel.ZeroConeT(len(eq)))
        n = lp.n_cols
        I = sp.identity(n, format="csr")
        ineq_blocks, ineq_rhs, meta = [], [], []
        for key, rows, sign, bound in (("row_ub", ineq, 1.0, lp.row_ub), ("row_lb", ineq, -1.0, lp.row_lb)):
            fin = rows[np.isfinite(bound[rows])]
            if len(fin):
                ineq_blocks.append(sign * A[fin]); ineq_rhs.append(sign * bound[fin]); meta.append((key, fin))
        for key, sign, bound in (("col_ub", 1.0, lp.col_ub), ("col_lb", -1.0, lp.col_lb)):
            fin = np.flatnonzero(np.isfinite(bound))
            if len(fin):
                ineq_blocks.append(sign * I[fin]); ineq_rhs.append(sign * bound[fin]); meta.append((key, fin))
        if ineq_blocks:
            blocks += ineq_blocks; rhs += ineq_rhs
            cones.append(clarabel.NonnegativeConeT(sum(b.shape[0] for b in ineq_blocks)))
        M = sp.vstack(blocks, format="csc")
        settings = clarabel.DefaultSettings()
        settings.verbose = verbose
        settings.tol_gap_abs = settings.tol_feas = settings.tol_gap_rel = eps
        settings.max_iter = max_iter
        if time_limit:
            settings.time_limit = float(time_limit)
        res = clarabel.DefaultSolver(sp.triu(P, format="csc"), c, M, np.concatenate(rhs).astype(float), cones,
                                     settings).solve()
        raw = str(res.status)
        ok = raw.endswith("Solved")  # AlmostSolved: met the reduced tolerances; raw_status keeps the distinction
        x = np.asarray(res.x) if ok else None
        obj = float(res.obj_val) if ok else None
        if ok:  # active-set guess for the polish: slack below dual (strict complementarity)
            zz, ss = np.asarray(res.z), np.asarray(res.s)
            pos = len(eq)
            guess = {k: np.zeros(lp.n_rows if k.startswith("row") else lp.n_cols, bool)
                     for k in ("row_ub", "row_lb", "col_ub", "col_lb")}
            for key, idx in meta:
                sl = slice(pos, pos + len(idx))
                guess[key][idx] = ss[sl] < zz[sl]
                pos += len(idx)
    else:
        raise ValueError(f"unknown QP solver {solver!r}")
    sol = Solution(status="optimal" if ok else "numerical" if "Numer" in raw else "other", objective=obj, x=x,
                   seconds=time.time() - t0, solver=solver, method="ipm", raw_status=raw)
    if ok:
        sol.violation = lp.violation(x)
        if polish_solution:
            t1 = time.time()
            xp, pinfo = polish(lp, x, active=guess, log=print if verbose else None)
            pinfo["seconds"] = round(time.time() - t1, 1)
            sol.info = pinfo
            if xp is not None:
                sol.x = xp
                sol.objective = float(0.5 * np.sum(lp.qdiag * xp ** 2) + lp.obj @ xp)
                sol.violation = lp.violation(xp)
                sol.raw_status = f"{raw}; polished"
            else:
                sol.raw_status = f"{raw}; polish failed ({pinfo.get('reason')})"
            sol.seconds = time.time() - t0
    return sol


# ---------------------------------------------------------------- active-set polish

def _active_from_point(lp: LP, x: np.ndarray, tol: float) -> dict[str, np.ndarray]:
    ax = lp.A @ x
    ineq = lp.row_lb != lp.row_ub

    def near(gap, b):
        return np.isfinite(b) & (gap <= tol * (1.0 + np.abs(np.where(np.isfinite(b), b, 0.0))))

    act = dict(row_ub=ineq & near(lp.row_ub - ax, lp.row_ub), row_lb=ineq & near(ax - lp.row_lb, lp.row_lb),
               col_ub=near(lp.col_ub - x, lp.col_ub), col_lb=near(x - lp.col_lb, lp.col_lb))
    for lo, hi, val, blo, bhi in (("row_lb", "row_ub", ax, lp.row_lb, lp.row_ub),
                                  ("col_lb", "col_ub", x, lp.col_lb, lp.col_ub)):
        both = act[lo] & act[hi]  # nearly equal bounds: keep the nearer side
        to_hi = both & (np.abs(bhi - val) < np.abs(val - blo))
        act[lo][to_hi] = False
        act[hi][both & ~to_hi] = False
    return act


def polish(lp: LP, x: np.ndarray, active: dict[str, np.ndarray] | None = None, tol_active: float = 1e-7,
           tol_primal: float = 1e-9, tol_dual: float = 1e-9, max_rounds: int = 30, reg: float = 1e-9,
           refine: int = 20, log=None) -> tuple[np.ndarray | None, dict]:
    """Active-set polish of an approximate QP solution (positive diagonal Hessian): min ½ xᵀQx + cᵀx.

    The active set (bounds and inequality rows held at a bound) is guessed from the solver's duals when given
    (`active`), else from the point. The equality-constrained QP on it is solved exactly through its KKT system
    (sparse LU of the regularised matrix, then iterative refinement on the exact one). If the point is primal
    feasible and every multiplier has the right sign, it satisfies the KKT conditions of the full QP and is its
    unique optimum. Otherwise violated constraints join the active set and wrong-sign ones leave (primal-dual active
    set iteration) for up to `max_rounds` rounds. Returns (x or None, info).
    """
    import scipy.sparse.linalg as spla

    q = np.asarray(lp.qdiag, float)
    c = np.asarray(lp.obj, float)
    if (q <= 0).any():
        return None, {"reason": "polish needs a positive diagonal Hessian"}
    A = lp.A.tocsr()
    eq = lp.row_lb == lp.row_ub
    act = {k: v.copy() for k, v in (active or _active_from_point(lp, x, tol_active)).items()}
    info: dict = {"rounds": 0}
    for rnd in range(1, max_rounds + 1):
        info["rounds"] = rnd
        at_ub, at_lb = act["col_ub"], act["col_lb"]
        free = ~(at_ub | at_lb)
        F = np.flatnonzero(free)
        xb = np.where(at_ub, lp.col_ub, np.where(at_lb, lp.col_lb, 0.0))
        xb[~np.isfinite(xb)] = 0.0
        R = np.flatnonzero(eq | act["row_ub"] | act["row_lb"])
        target = np.where(eq | act["row_ub"], lp.row_ub, lp.row_lb)[R]
        AR = A[R]
        r = target - AR @ xb
        M = AR[:, F].tocsr()
        empty = np.diff(M.indptr) == 0
        if empty.any():  # rows whose columns are all held at bounds: consistent, or the guess holds too many
            bad = empty & (np.abs(r) > tol_primal * (1 + np.abs(target)))
            if bad.any():
                cols = np.unique(AR[np.flatnonzero(bad)].indices)
                act["col_ub"][cols] = act["col_lb"][cols] = False
                continue
            keep = np.flatnonzero(~empty)
            R, target, r, M = R[keep], target[keep], r[keep], M[keep]
        nf, nr = len(F), len(R)
        K = sp.bmat([[sp.diags(q[F] + reg), M.T], [M, -reg * sp.identity(nr)]], format="csc")
        K0 = sp.bmat([[sp.diags(q[F]), M.T], [M, sp.csc_matrix((nr, nr))]], format="csc")
        rhs = np.concatenate([-c[F], r])
        try:
            lu = spla.splu(K, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})
        except RuntimeError as e:
            return None, {**info, "reason": f"factorisation failed: {e}"}
        z = lu.solve(rhs)
        scale = 1.0 + np.abs(rhs).max()
        for _ in range(refine):
            res = rhs - K0 @ z
            if np.abs(res).max() <= 1e-13 * scale:
                break
            z += lu.solve(res)
        info["kkt_residual"] = float(np.abs(rhs - K0 @ z).max())
        xn = xb.copy()
        xn[F] = z[:nf]
        y = np.zeros(lp.n_rows)
        y[R] = z[nf:]
        # primal feasibility of what is not held
        ax = A @ xn
        tp_r = tol_primal * (1 + np.abs(np.where(np.isfinite(lp.row_ub), lp.row_ub, 0.0)))
        tp_rl = tol_primal * (1 + np.abs(np.where(np.isfinite(lp.row_lb), lp.row_lb, 0.0)))
        held_r = eq | act["row_ub"] | act["row_lb"]
        viol_rub = ~held_r & (ax > lp.row_ub + tp_r)
        viol_rlb = ~held_r & (ax < lp.row_lb - tp_rl)
        tp_c = tol_primal * (1 + np.abs(np.where(np.isfinite(lp.col_ub), lp.col_ub, 0.0)))
        tp_cl = tol_primal * (1 + np.abs(np.where(np.isfinite(lp.col_lb), lp.col_lb, 0.0)))
        viol_cub = free & (xn > lp.col_ub + tp_c)
        viol_clb = free & (xn < lp.col_lb - tp_cl)
        # dual signs: rows held at ub need y >= 0, at lb y <= 0; columns at lb need g >= 0, at ub g <= 0
        g = q * xn + c + A.T @ y
        td = tol_dual * (1 + np.abs(g).max())
        wrong_rub = act["row_ub"] & (y < -td)
        wrong_rlb = act["row_lb"] & (y > td)
        wrong_cub = at_ub & (g > td)
        wrong_clb = at_lb & (g < -td)
        n_p = int(viol_rub.sum() + viol_rlb.sum() + viol_cub.sum() + viol_clb.sum())
        n_d = int(wrong_rub.sum() + wrong_rlb.sum() + wrong_cub.sum() + wrong_clb.sum())
        if log:
            log(f"polish round {rnd}: {nf} free columns, {nr} rows held; {n_p} primal and {n_d} sign violations; "
                f"KKT residual {info['kkt_residual']:.1e}")
        if n_p == 0 and n_d == 0:
            info.update(primal_violations=0, sign_violations=0, n_free=nf, n_rows_held=nr)
            return xn, info
        act["row_ub"] = (act["row_ub"] & ~wrong_rub) | viol_rub
        act["row_lb"] = (act["row_lb"] & ~wrong_rlb) | viol_rlb
        act["col_ub"] = (act["col_ub"] & ~wrong_cub) | viol_cub
        act["col_lb"] = (act["col_lb"] & ~wrong_clb) | viol_clb
    info.update(primal_violations=n_p, sign_violations=n_d, reason="no consistent active set")
    return None, info
