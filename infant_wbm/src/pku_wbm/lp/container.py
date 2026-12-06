"""Sparse LP/QP container for whole-body models.

    optimise   obj·x (+ ½ xᵀ diag(qdiag) x when minimising a QP)
    subject to row_lb ≤ A x ≤ row_ub,   col_lb ≤ x ≤ col_ub

Columns [0, n_rxn) are the model's reactions in model order; columns after them are auxiliary (lifting variables,
dummy reactions added by an analysis). Rows are the mass balances, then the coupling rows in the chosen form, then
whatever an analysis adds.

Coupling forms (`from_model(coupling=...)`):

* "rows"    the model's C v (dsense) d rows as they are, coefficients up to 20,000.
* "lifted"  every coupling column whose |coefficient| exceeds `lift_to` gets an auxiliary w = s·v with
            s = max|C[:, k]| / lift_to, and its coupling entries move to w divided by s. Exact; the coefficient range
            drops from 2e4 to 1e3 (3.3x faster IPM on the infant day models).
* "none"    no coupling rows (for diagnostics only).

`coupling_bounds()` turns coupling rows into column bounds when the whole-body objective is fixed or bounded, using
the exact proportionality v_bio,o = a_o · v_Whole implied by the dummy-metabolite balances.
"""

from __future__ import annotations

import copy as _copy
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from ..io.matlab import CbModel

INF = np.inf


def sense_to_bounds(rhs: np.ndarray, sense: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    sense = np.asarray(sense)
    lo = np.where(sense == "L", -INF, rhs).astype(float)
    hi = np.where(sense == "G", INF, rhs).astype(float)
    bad = ~np.isin(sense, ["E", "L", "G"])
    if bad.any():
        raise ValueError(f"unknown constraint senses {set(sense[bad])}")
    return lo, hi


@dataclass
class LP:
    A: sp.csr_matrix
    row_lb: np.ndarray
    row_ub: np.ndarray
    col_lb: np.ndarray
    col_ub: np.ndarray
    obj: np.ndarray
    maximize: bool = True
    col_names: list[str] = field(default_factory=list)
    row_names: list[str] = field(default_factory=list)
    n_rxn: int = 0
    qdiag: np.ndarray | None = None
    info: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._col_index: dict[str, int] | None = None

    @property
    def n_rows(self) -> int:
        return self.A.shape[0]

    @property
    def n_cols(self) -> int:
        return self.A.shape[1]

    def copy(self) -> LP:
        new = _copy.copy(self)
        new.A = self.A.copy()
        for name in ("row_lb", "row_ub", "col_lb", "col_ub", "obj"):
            setattr(new, name, getattr(self, name).copy())
        new.qdiag = None if self.qdiag is None else self.qdiag.copy()
        new.col_names, new.row_names = list(self.col_names), list(self.row_names)
        new.info = _copy.deepcopy(self.info)
        new._col_index = None
        return new

    def col(self, name: str) -> int:
        if self._col_index is None:
            self._col_index = {c: i for i, c in enumerate(self.col_names)}
        return self._col_index[name]

    def add_rows(self, A_new: sp.spmatrix, lb: np.ndarray, ub: np.ndarray, names: list[str] | None = None) -> range:
        A_new = sp.csr_matrix(A_new)
        if A_new.shape[1] != self.n_cols:
            A_new = sp.csr_matrix((A_new.data, A_new.indices, A_new.indptr), shape=(A_new.shape[0], self.n_cols))
        start = self.n_rows
        self.A = sp.vstack([self.A, A_new], format="csr")
        self.row_lb = np.concatenate([self.row_lb, np.broadcast_to(lb, A_new.shape[0])]).astype(float)
        self.row_ub = np.concatenate([self.row_ub, np.broadcast_to(ub, A_new.shape[0])]).astype(float)
        self.row_names += names or [f"row_{i}" for i in range(start, self.n_rows)]
        return range(start, self.n_rows)

    def add_cols(self, A_cols: sp.spmatrix | None, lb, ub, obj=0.0, names: list[str] | None = None,
                 k: int | None = None) -> range:
        """Append k columns; A_cols is n_rows x k (None: empty columns)."""
        k = A_cols.shape[1] if A_cols is not None else int(k)
        A_cols = sp.csr_matrix((self.n_rows, k)) if A_cols is None else sp.csr_matrix(A_cols)
        start = self.n_cols
        self.A = sp.hstack([self.A, A_cols], format="csr")
        self.col_lb = np.concatenate([self.col_lb, np.broadcast_to(lb, k)]).astype(float)
        self.col_ub = np.concatenate([self.col_ub, np.broadcast_to(ub, k)]).astype(float)
        self.obj = np.concatenate([self.obj, np.broadcast_to(obj, k)]).astype(float)
        if self.qdiag is not None:
            self.qdiag = np.concatenate([self.qdiag, np.zeros(k)])
        self.col_names += names or [f"col_{i}" for i in range(start, start + k)]
        self._col_index = None
        return range(start, self.n_cols)

    def violation(self, x: np.ndarray) -> dict[str, float]:
        """Largest bound and row violations of a point (absolute)."""
        ax = self.A @ x
        row = np.maximum(self.row_lb - ax, ax - self.row_ub)
        col = np.maximum(self.col_lb - x, x - self.col_ub)
        return {"max_row_violation": float(max(row.max(initial=0.0), 0.0)),
                "max_col_violation": float(max(col.max(initial=0.0), 0.0))}


def from_model(model: CbModel, coupling: str = "rows", lift_to: float = 1000.0) -> LP:
    """Build the LP of a COBRA model: mass balances, bounds, objective and coupling in the requested form."""
    n = model.n_rxns
    blocks = [model.S.tocsr()]
    lo, hi = sense_to_bounds(model.b, model.csense)
    row_lb, row_ub, names = [lo], [hi], list(model.mets)
    col_lb, col_ub = model.lb.astype(float).copy(), model.ub.astype(float).copy()
    obj = model.c.astype(float).copy()
    col_names = list(model.rxns)
    info: dict = {"model": model.id, "coupling": coupling}
    n_aux = 0

    if coupling not in ("rows", "lifted", "none"):
        raise ValueError(f"unknown coupling form {coupling!r}")
    if model.C is not None and coupling != "none":
        dlo, dhi = sense_to_bounds(model.d, model.dsense)
        C = model.C.tocoo()
        if coupling == "rows":
            blocks.append(model.C.tocsr())
        else:
            big = np.abs(C.data) > lift_to
            kcols = np.unique(C.col[big])
            n_aux = len(kcols)
            aux_of = np.full(n, -1)
            aux_of[kcols] = np.arange(n_aux)
            scale = np.zeros(n)
            np.maximum.at(scale, C.col[big], np.abs(C.data[big]) / lift_to)
            col = np.where(big, n + aux_of[C.col], C.col)
            val = np.where(big, C.data / np.where(big, scale[C.col], 1.0), C.data)
            blocks.append(sp.csr_matrix((val, (C.row, col)), shape=(C.shape[0], n + n_aux)))
            link = sp.csr_matrix((np.concatenate([-scale[kcols], np.ones(n_aux)]),
                                  (np.tile(np.arange(n_aux), 2), np.concatenate([kcols, n + np.arange(n_aux)]))),
                                 shape=(n_aux, n + n_aux))
            info["lift"] = {"columns": [model.rxns[k] for k in kcols], "scale": scale[kcols].tolist()}
        row_lb.append(dlo)
        row_ub.append(dhi)
        names += list(model.ctrs)
        if coupling == "lifted":
            blocks.append(link)
            row_lb.append(np.zeros(n_aux))
            row_ub.append(np.zeros(n_aux))
            names += [f"lift_{model.rxns[k]}" for k in kcols]
            col_lb = np.concatenate([col_lb, np.full(n_aux, -INF)])
            col_ub = np.concatenate([col_ub, np.full(n_aux, INF)])
            obj = np.concatenate([obj, np.zeros(n_aux)])
            col_names += [f"lift_{model.rxns[k]}" for k in kcols]

    width = n + n_aux
    blocks = [b if b.shape[1] == width else sp.hstack([b, sp.csr_matrix((b.shape[0], width - b.shape[1]))])
              for b in blocks]
    return LP(A=sp.vstack(blocks, format="csr"), row_lb=np.concatenate(row_lb), row_ub=np.concatenate(row_ub),
              col_lb=col_lb, col_ub=col_ub, obj=obj, maximize=model.osense < 0, col_names=col_names,
              row_names=names, n_rxn=n, info=info)


# ---------------------------------------------------------------- coupling as bounds

def coupling_targets(model: CbModel, threshold: float = 100.0) -> np.ndarray:
    """Columns that carry the large coupling coefficients (the organ biomass reactions)."""
    C = model.C.tocoo()
    return np.unique(C.col[np.abs(C.data) > threshold])


def proportionality(model: CbModel, whole: int, targets: np.ndarray, max_depth: int = 4) -> dict[int, float]:
    """a_k with v_k = a_k · v_whole for each target k, implied by S rows with exactly two entries (b = 0, 'E').

    The organ biomass reaction produces a dummy metabolite that only the whole-body reaction consumes, so the chain
    target → (intermediates) → whole is a sequence of two-entry balances. Targets without such a chain are omitted.
    """
    Sc, Sr = model.S.tocsc(), model.S.tocsr()
    eq = (model.csense == "E") & (model.b == 0)

    def follow(k: int, seen: frozenset, depth: int) -> float | None:
        if k == whole:
            return 1.0
        if depth > max_depth:
            return None
        for r in Sc.indices[Sc.indptr[k]:Sc.indptr[k + 1]]:
            if not eq[r] or Sr.indptr[r + 1] - Sr.indptr[r] != 2:
                continue
            cols = Sr.indices[Sr.indptr[r]:Sr.indptr[r + 1]]
            vals = Sr.data[Sr.indptr[r]:Sr.indptr[r + 1]]
            j = int(cols[0] if cols[1] == k else cols[1])
            if j in seen:
                continue
            ck, cj = (vals[0], vals[1]) if cols[0] == k else (vals[1], vals[0])
            f = follow(j, seen | {j}, depth + 1)
            if f is not None:
                return float(-cj / ck * f)
        return None

    out = {}
    for k in targets:
        a = follow(int(k), frozenset({int(k)}), 0)
        if a is not None:
            out[int(k)] = a
    return out


@dataclass
class CouplingBounds:
    lb: np.ndarray  # column bounds of the reactions, tightened
    ub: np.ndarray
    keep_rows: np.ndarray  # coupling rows that did not reduce to a bound (indices into model.C)
    infeasible_rows: np.ndarray  # rows that reduced to a violated constant constraint
    a: dict[int, float]
    n_bounds_tightened: int


def coupling_bounds(model: CbModel, whole: str | int, w_lo: float, w_hi: float | None = None,
                    threshold: float = 100.0) -> CouplingBounds:
    """Replace coupling rows by column bounds, given v_whole ∈ [w_lo, w_hi] (w_hi = None: fixed at w_lo).

    With v_whole fixed the result is exact. With an interval it is the loosest bound over the interval, i.e. a
    relaxation: solve, then add back the coupling rows the solution violates (see `violated_coupling_rows`).
    """
    whole = model.rxn(whole) if isinstance(whole, str) else int(whole)
    w_hi = w_lo if w_hi is None else w_hi
    targets = coupling_targets(model, threshold)
    a = proportionality(model, whole, targets)
    C = model.C.tocoo()
    a_vec = np.full(model.n_rxns, np.nan)
    for k, v in a.items():
        a_vec[k] = v
    is_t = ~np.isnan(a_vec[C.col])
    nrow = C.shape[0]
    # constant part per row at both ends of the interval: Σ_k C_rk a_k W
    unit = np.bincount(C.row[is_t], weights=C.data[is_t] * a_vec[C.col[is_t]], minlength=nrow)
    rest = ~is_t
    count = np.bincount(C.row[rest], minlength=nrow)
    lb, ub = model.lb.astype(float).copy(), model.ub.astype(float).copy()

    one = np.flatnonzero(count == 1)
    sel = rest & np.isin(C.row, one)
    r, j, alpha = C.row[sel], C.col[sel], C.data[sel]
    sense = model.dsense[r]
    # α v_j (sense) d − unit·W, evaluated at both interval ends; keep the loosest
    rhs_lo = model.d[r] - unit[r] * w_lo
    rhs_hi = model.d[r] - unit[r] * w_hi
    q_lo, q_hi = rhs_lo / alpha, rhs_hi / alpha
    upper = ((sense == "L") & (alpha > 0)) | ((sense == "G") & (alpha < 0)) | (sense == "E")
    lower = ((sense == "L") & (alpha < 0)) | ((sense == "G") & (alpha > 0)) | (sense == "E")
    ub_cand = np.maximum(q_lo, q_hi)  # loosest upper bound
    lb_cand = np.minimum(q_lo, q_hi)  # loosest lower bound
    if (sense == "E").any() and w_hi != w_lo:
        raise ValueError("equality coupling rows cannot be relaxed over an interval")
    np.minimum.at(ub, j[upper], ub_cand[upper])
    np.maximum.at(lb, j[lower], lb_cand[lower])
    n_changed = int((lb != model.lb).sum() + (ub != model.ub).sum())

    zero = np.flatnonzero(count == 0)
    infeasible = []
    for rr in zero:  # constant rows: 0 (sense) d − unit·W
        for w in {w_lo, w_hi}:
            val = unit[rr] * w
            s = model.dsense[rr]
            if (s == "L" and val > model.d[rr] + 1e-9) or (s == "G" and val < model.d[rr] - 1e-9) or (
                    s == "E" and abs(val - model.d[rr]) > 1e-9):
                infeasible.append(rr)
    return CouplingBounds(lb=lb, ub=ub, keep_rows=np.flatnonzero(count >= 2), infeasible_rows=np.array(infeasible),
                          a=a, n_bounds_tightened=n_changed)


def violated_coupling_rows(model: CbModel, x: np.ndarray, tol: float = 1e-6) -> np.ndarray:
    """Coupling rows of the model that the reaction fluxes x[:n_rxn] violate by more than tol (scaled by |d|+1)."""
    cx = model.C @ x[:model.n_rxns]
    lo, hi = sense_to_bounds(model.d, model.dsense)
    viol = np.maximum(lo - cx, cx - hi) / (1.0 + np.abs(model.d))
    return np.flatnonzero(viol > tol)


def from_model_fixed_whole(model: CbModel, whole: str | int, value: float, threshold: float = 100.0) -> LP:
    """The LP with v_whole fixed at `value` and the coupling rows replaced by the column bounds they imply (exact).

    Rows that do not reduce to a single column stay as rows: in the infant models, the 2,430 sIEC rows, which couple
    to both the sIEC biomass and the enterocyte-shedding reaction. About 103k of the 105-109k rows, and all their
    2e4 coefficients, leave the LP.
    """
    w = model.rxn(whole) if isinstance(whole, str) else int(whole)
    cb = coupling_bounds(model, w, value, threshold=threshold)
    if len(cb.infeasible_rows):
        raise ValueError(f"{len(cb.infeasible_rows)} coupling rows are infeasible at v_whole = {value}")
    crossed = np.flatnonzero(cb.lb > cb.ub)
    if len(crossed):
        names = ", ".join(model.rxns[k] for k in crossed[:5])
        raise ValueError(f"{len(crossed)} reactions get lb > ub at v_whole = {value} (e.g. {names})")
    lp = from_model(model, coupling="none")
    n = model.n_rxns
    lp.col_lb[:n], lp.col_ub[:n] = cb.lb, cb.ub
    lp.col_lb[w] = lp.col_ub[w] = value
    if len(cb.keep_rows):
        lo, hi = sense_to_bounds(model.d[cb.keep_rows], model.dsense[cb.keep_rows])
        lp.add_rows(model.C[cb.keep_rows], lo, hi, [model.ctrs[i] for i in cb.keep_rows])
    lp.info.update(coupling="bounds", kept_rows=int(len(cb.keep_rows)), bounds_tightened=cb.n_bounds_tightened)
    return lp
