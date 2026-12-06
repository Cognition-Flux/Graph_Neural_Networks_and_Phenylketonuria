"""Graph tensors and node features shared by every model and every network (single cell, Human-GEM, whole body).

The LP graph: reactions are variables, metabolites are constraints. Four normalised sparse operators carry messages:

    rxn <- substrates   (Sub^T)        rxn <- products    (Prod^T)
    met <- consumers    (Sub)          met <- producers   (Prod)

where Sub/Prod hold w(|S_ij|) for S_ij < 0 / > 0. Variants:
    log1p   w = log1p(|S|) (default)      raw   w = |S| / max|S|      sign   w = 1 (direction kept)
    2022    undirected and unweighted: both channels = 1[S != 0] (the 2022 study's representation)
    rewired degree-preserving double-edge swaps of each channel (coefficients move with their edges)
Node features use only annotations every network has (no subsystem labels in the backbone).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
import scipy.sparse as sp

from pku_wbm.screen import protocol as P

ELEMENTS = ("C", "H", "N", "O", "P", "S")
ATOMIC_MASS = {"C": 12.011, "H": 1.008, "N": 14.007, "O": 15.999, "P": 30.974, "S": 32.06, "Fe": 55.845, "Co": 58.933,
               "Na": 22.990, "K": 39.098, "Cl": 35.45, "Ca": 40.078, "Mg": 24.305, "Zn": 65.38, "Cu": 63.546,
               "Se": 78.971, "I": 126.904, "F": 18.998, "Mn": 54.938, "Mo": 95.95, "R": 0.0, "X": 0.0}
COMPS = ("c", "e", "g", "i", "l", "m", "n", "r", "x")
WBM_ORGANS = ("Adipocytes", "Agland", "Bcells", "Brain", "Breast", "CD4Tcells", "Cervix", "Colon", "Gall", "Heart",
              "Kidney", "Liver", "Lung", "Monocyte", "Muscle", "Nkcells", "Ovary", "Pancreas", "Platelet",
              "Prostate", "Pthyroidgland", "RBC", "Retina", "Scord", "Skin", "Spleen", "Stomach", "Testis",
              "Thyroidgland", "Urinarybladder", "Uterus", "sIEC")
_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(f: str) -> dict[str, int] | None:
    f = (f or "").strip()
    if not f or f in ("[]", "NA") or not re.fullmatch(r"([A-Z][a-z]?\d*)+", f):
        return None
    out: dict[str, int] = {}
    for el, n in _FORMULA.findall(f):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def organ_of(met_or_rxn: str) -> str:
    head = met_or_rxn.split("_", 1)[0]
    return head if head in WBM_ORGANS else ""


def base_id(met: str) -> str:
    """Metabolite identity without compartment (and organ) tags, for the transport flag."""
    m = re.sub(r"\[[A-Za-z]+\]$", "", met)
    o = organ_of(m)
    if o:
        m = m[len(o) + 1:]
    if m.startswith("MAM"):
        return m[:-1]
    return re.sub(r"_[a-z]$", "", m)


@dataclass
class GraphData:
    kind: str
    S: sp.csc_matrix
    rxns: list[str]
    mets: list[str]
    Xr: np.ndarray                 # reaction static features
    Xm: np.ndarray                 # metabolite static features
    xr_names: list[str]
    xm_names: list[str]
    biomass: int
    markers: np.ndarray            # reaction indices of the marker exchanges
    marker_W: np.ndarray
    rxn_subsystem: list[str]
    met_comp: list[str]
    organ_r: list[str] = field(default_factory=list)
    organ_m: list[str] = field(default_factory=list)
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def n_rxns(self) -> int:
        return self.S.shape[1]

    @property
    def n_mets(self) -> int:
        return self.S.shape[0]


def _ec_first_digit(ec: str) -> int:
    m = re.search(r"(\d)\.", ec or "")
    return int(m.group(1)) if m else 0


def build_graph(kind: str, S: sp.csc_matrix, rxns: Sequence[str], mets: Sequence[str], lb: np.ndarray, ub: np.ndarray,
                biomass: int, boundary: np.ndarray, formulas: Sequence[str], charges: Sequence[float] | None,
                ec: Sequence[str] | None, markers: Sequence[int], marker_W: Sequence[float],
                subsystems: Sequence[str]) -> GraphData:
    S = sp.csc_matrix(S)
    m, n = S.shape
    Sr = sp.csr_matrix(S)
    deg_m = np.diff(Sr.indptr)
    deg_r = np.diff(S.indptr)
    nsub = np.asarray((S < 0).sum(axis=0)).ravel()
    nprod = np.asarray((S > 0).sum(axis=0)).ravel()
    comp = [P.met_compartment(x) for x in mets]
    is_bound = np.zeros(n, bool)
    is_bound[boundary] = True
    is_marker = np.zeros(n, bool)
    is_marker[list(markers)] = True
    logW = np.zeros(n)
    logW[list(markers)] = np.log1p(np.asarray(marker_W, float)) / 8.0
    transport = np.zeros(n)
    for j in range(n):
        idx = S.indices[S.indptr[j]:S.indptr[j + 1]]
        bases = [base_id(mets[i]) for i in idx]
        comps = [comp[i] for i in idx]
        transport[j] = float(any(bases.count(b) > 1 and len({c for bb, c in zip(bases, comps) if bb == b}) > 1 for b in set(bases)))
    ecd = np.array([_ec_first_digit(e) for e in (ec or [""] * n)])
    fin_lb = np.isfinite(lb) & (lb < 0)
    fin_ub = np.isfinite(ub) & (ub > 0)
    Xr = np.c_[np.isneginf(lb), lb == 0, fin_lb, np.isposinf(ub), ub == 0, fin_ub, (lb < 0) & (ub > 0), is_bound,
               is_marker, logW, np.arange(n) == biomass, transport,
               np.eye(8)[ecd], np.log1p(deg_r) / 4, np.log1p(nsub) / 4, np.log1p(nprod) / 4].astype(np.float32)
    xr_names = ["lb_-inf", "lb_0", "lb_capped", "ub_+inf", "ub_0", "ub_capped", "reversible", "boundary", "marker",
                "log1p_W", "biomass", "transport", "ec_none"] + [f"ec_{k}" for k in range(1, 8)] + ["log1p_deg", "log1p_sub", "log1p_prod"]
    # metabolites
    comp1h = np.zeros((m, len(COMPS) + 2), np.float32)
    for i, c in enumerate(comp):
        if c in COMPS:
            comp1h[i, COMPS.index(c)] = 1
        else:
            comp1h[i, COMPS.index("e")] = 1
            comp1h[i, -1] = 1              # biofluid / lumen / other extracellular compartment (whole body)
    el = np.zeros((m, len(ELEMENTS)), np.float32)
    has_f = np.zeros(m, np.float32)
    mass = np.zeros(m, np.float32)
    for i, f in enumerate(formulas):
        d = parse_formula(f)
        if d:
            has_f[i] = 1
            el[i] = [np.log1p(d.get(e, 0)) / 4 for e in ELEMENTS]
            mass[i] = np.log1p(sum(ATOMIC_MASS.get(k, 0.0) * v for k, v in d.items())) / 8
    if charges is None:
        ch, ch_miss = np.zeros(m), np.ones(m)
    else:
        ch = np.nan_to_num(np.asarray(charges, float)) / 5
        ch_miss = (~np.isfinite(np.asarray(charges, float))).astype(float)
    cur = np.zeros(m, np.float32)
    cur[np.argsort(-deg_m)[:25]] = 1
    Xm = np.c_[comp1h, ch, ch_miss, el, has_f, mass, cur, np.log1p(deg_m) / 8].astype(np.float32)
    xm_names = [f"comp_{c}" for c in COMPS] + ["comp_other", "biofluid", "charge", "charge_missing"] + \
               [f"el_{e}" for e in ELEMENTS] + ["has_formula", "log_mass", "currency", "log1p_deg"]
    return GraphData(kind=kind, S=S, rxns=list(rxns), mets=list(mets), Xr=Xr, Xm=Xm, xr_names=xr_names,
                     xm_names=xm_names, biomass=int(biomass), markers=np.asarray(markers, int),
                     marker_W=np.asarray(marker_W, float), rxn_subsystem=list(subsystems), met_comp=comp,
                     organ_r=[organ_of(r) for r in rxns], organ_m=[organ_of(x) for x in mets])


def incidence(S: sp.csc_matrix, variant: str = "log1p", norm: str = "sym", seed: int = 0) -> dict[str, sp.csr_matrix]:
    """The four message operators of a variant (scipy CSR, float32)."""
    S = sp.csc_matrix(S)
    C = sp.coo_matrix(S)
    if variant == "rewired":
        C = rewire(C, seed)
        variant = "log1p"
    neg, pos = C.data < 0, C.data > 0
    if variant == "log1p":
        w = np.log1p(np.abs(C.data))
    elif variant == "raw":
        w = np.abs(C.data) / np.abs(C.data).max()
    elif variant in ("sign", "2022"):
        w = np.ones_like(C.data)
    else:
        raise ValueError(variant)
    shape = C.shape
    if variant == "2022":
        B = sp.csr_matrix((w, (C.row, C.col)), shape=shape)
        Sub = Prod = B
    else:
        Sub = sp.csr_matrix((w[neg], (C.row[neg], C.col[neg])), shape=shape)
        Prod = sp.csr_matrix((w[pos], (C.row[pos], C.col[pos])), shape=shape)

    def nrm(A: sp.csr_matrix) -> tuple[sp.csr_matrix, sp.csr_matrix]:
        dm = np.asarray(A.sum(axis=1)).ravel()
        dr = np.asarray(A.sum(axis=0)).ravel()
        if norm == "sym":
            a = sp.diags(1 / np.sqrt(np.maximum(dm, 1e-12))) @ A @ sp.diags(1 / np.sqrt(np.maximum(dr, 1e-12)))
            return sp.csr_matrix(a, dtype=np.float32), sp.csr_matrix(a.T, dtype=np.float32)
        a_m = sp.diags(1 / np.maximum(dm, 1e-12)) @ A          # met <- mean over its reactions
        a_r = sp.diags(1 / np.maximum(dr, 1e-12)) @ A.T        # rxn <- mean over its metabolites
        return sp.csr_matrix(a_m, dtype=np.float32), sp.csr_matrix(a_r, dtype=np.float32)

    sub_m, sub_r = nrm(Sub)
    prod_m, prod_r = nrm(Prod)
    return {"met_from_consumers": sub_m, "met_from_producers": prod_m, "rxn_from_substrates": sub_r,
            "rxn_from_products": prod_r}


def rewire(C: sp.coo_matrix, seed: int, factor: int = 10) -> sp.coo_matrix:
    """Degree-preserving double-edge swaps within each sign channel (metabolite endpoints are exchanged)."""
    rng = np.random.default_rng(seed)
    row, col, data = C.row.copy(), C.col.copy(), C.data.copy()
    for mask in (data < 0, data > 0):
        idx = np.flatnonzero(mask)
        edges = set(zip(row[idx].tolist(), col[idx].tolist()))
        for _ in range(factor * len(idx)):
            a, b = rng.choice(idx, 2, replace=False)
            ra, ca, rb, cb = row[a], col[a], row[b], col[b]
            if ra == rb or ca == cb or (rb, ca) in edges or (ra, cb) in edges:
                continue
            edges.discard((ra, ca)); edges.discard((rb, cb))
            edges.add((rb, ca)); edges.add((ra, cb))
            row[a], row[b] = rb, ra
    return sp.coo_matrix((data, (row, col)), shape=C.shape)
