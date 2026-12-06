"""The defect screen's protocol on a single-cell (or any constraint-based) network.

Pieces, in the order a screen uses them:

1. ``Network``: the model's matrix, bounds, rules and annotations, with its boundary reactions found structurally
   (one stoichiometric entry).
2. ``cap_free_bounds``: every bound is 0 or ±inf except nutrient uptake (<= cap where the model allows uptake). Free
   species (O2, H2O, H+, Pi, SO4, Na+, K+) are unbounded. All LP values are then exactly proportional to the nutrient
   cap, so values normalised by the wild type depend on no arbitrary number.
3. ``essential_sets``: the reactions whose gene rule is false when one gene (all isoforms) is deleted.
4. ``Session``: a thin warm-start HiGHS wrapper (maximisation, optional helper columns D_k = s_k * sum_{r in R_k} v_r).
5. Wild-type maxima, gene-set capacities (z+, z-), lethality and eligibility.

The two-arm protocol itself (healthy arm: s * sum_R v >= 0.75 z; defect arm: v_R = 0) runs in ``table.py``.
"""

from __future__ import annotations

import multiprocessing as mp
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Any, Callable, Iterable, Sequence

import numpy as np
import scipy.sparse as sp

from ..io.matlab import CbModel, load_mat_model

INF = np.inf

FREE_SPECIES = {
    "redhuman": ("o2_e", "h2o_e", "h_e", "pi_e", "so4_e", "na1_e", "k_e"),
    "humangem": ("MAM02630e", "MAM02040e", "MAM02039e", "MAM02751e", "MAM02946e", "MAM02519e", "MAM02200e"),
    "toy": ("o2_e",),
}
PEPTIDE = re.compile(r"(ala|arg|asn|asp|cys|gln|glu|gly|his|ile|leu|lys|met|phe|pro|ser|thr|trp|tyr|val){2,3}_e")
_COMP_BRACKET = re.compile(r"\[([A-Za-z]+)\]$")


def met_compartment(met_id: str) -> str:
    """Compartment of a metabolite id: 'phe_L_c' -> c (Recon), 'MAM02630e' -> e (Human-GEM), 'x[bc]' -> bc (WBM)."""
    m = _COMP_BRACKET.search(met_id)
    if m:
        return m.group(1)
    if "_" in met_id and len(met_id.rsplit("_", 1)[1]) == 1:
        return met_id.rsplit("_", 1)[1]
    if met_id.startswith("MAM"):
        return met_id[-1]
    return "?"


@dataclass
class Network:
    """A constraint-based network prepared for the screen."""

    kind: str
    rxns: list[str]
    mets: list[str]
    S: sp.csc_matrix
    lb0: np.ndarray
    ub0: np.ndarray
    rules: list[str]
    subsystems: list[str]
    met_names: list[str]
    biomass: int
    closed: tuple[int, ...] = ()
    fields: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.S = sp.csc_matrix(self.S)
        self.S.sort_indices()
        nnz = np.diff(self.S.indptr)
        ex = np.flatnonzero(nnz == 1)
        ex = ex[ex != self.biomass]
        self.ex = ex
        self.ex_sign = np.array([self.S.data[self.S.indptr[j]] for j in ex])
        self.ex_met = [self.mets[self.S.indices[self.S.indptr[j]]] for j in ex]
        self.rxn_index = {r: i for i, r in enumerate(self.rxns)}
        self.met_index = {m: i for i, m in enumerate(self.mets)}
        self.ex_pos = {int(j): k for k, j in enumerate(ex)}

    @property
    def n_mets(self) -> int:
        return self.S.shape[0]

    @property
    def n_rxns(self) -> int:
        return self.S.shape[1]

    def secretion_sign(self, j: int) -> float:
        """Objective coefficient that maximises net secretion through boundary reaction j."""
        return 1.0 if self.ex_sign[self.ex_pos[int(j)]] < 0 else -1.0

    @classmethod
    def from_model(cls, model: CbModel, kind: str, biomass: str | None = None,
                   closed: Sequence[str] = ()) -> "Network":
        rules = [r if r not in ("[]",) else "" for r in (model.str_field("grRules") or [""] * model.n_rxns)]
        subs = model.str_field("subSystems") or [""] * model.n_rxns
        names = model.str_field("metNames") or list(model.mets)
        if biomass is None:
            obj = np.flatnonzero(model.c)
            if len(obj) != 1:
                raise ValueError(f"cannot infer the biomass reaction: {len(obj)} objective entries")
            jb = int(obj[0])
        else:
            jb = model.rxn(biomass)
        cl = tuple(model.rxn(r) for r in closed if r in model.rxn_index)
        return cls(kind=kind, rxns=list(model.rxns), mets=list(model.mets), S=model.S, lb0=model.lb.astype(float),
                   ub0=model.ub.astype(float), rules=[str(r) for r in rules], subsystems=[str(s) for s in subs],
                   met_names=[str(n) for n in names], biomass=jb, closed=cl, fields=model.fields)


def load_network(kind: str, path: str | os.PathLike) -> Network:
    """The two single-cell networks of the programme."""
    model = load_mat_model(path)
    if kind == "redhuman":
        return Network.from_model(model, kind, biomass="biomass", closed=("biomass_maintenance",))
    if kind == "humangem":
        return Network.from_model(model, kind, biomass="MAR13082")
    raise ValueError(kind)


# ---------------------------------------------------------------- medium

def cap_free_bounds(net: Network, nutrient_cap: float = 1.0, free: Iterable[str] | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Bounds of the cap-free medium: 0 or ±inf everywhere except nutrient uptake (<= nutrient_cap where the model
    allows uptake). Closed directions of the original model stay closed; ``net.closed`` reactions are fixed at 0."""
    lb = np.where(net.lb0 < 0, -INF, 0.0)
    ub = np.where(net.ub0 > 0, INF, 0.0)
    free = set(FREE_SPECIES.get(net.kind, ()) if free is None else free)
    for k, j in enumerate(net.ex):
        if net.ex_met[k] in free:
            continue
        if net.ex_sign[k] < 0 and net.lb0[j] < 0:      # met ->  : uptake is negative flux
            lb[j] = -nutrient_cap
        if net.ex_sign[k] > 0 and net.ub0[j] > 0:      # -> met  : uptake is positive flux
            ub[j] = nutrient_cap
    for j in net.closed:
        lb[j] = ub[j] = 0.0
    return lb, ub


# ---------------------------------------------------------------- gene rules

_TOK = re.compile(r"\(|\)|[^\s()]+")


def gene_key(token: str) -> str:
    """Isoforms count as one gene: Recon 'ENTREZ.n' -> 'ENTREZ'; anything else (Ensembl ids) unchanged."""
    return token.split(".")[0] if re.fullmatch(r"\d+\.\d+", token) else token


def compile_rule(rule: str) -> tuple[list[str], Any] | None:
    """(gene keys, compiled boolean expression over g[i]) for a rule, or None if the rule is empty."""
    rule = (rule or "").strip()
    if not rule or rule == "[]":
        return None
    toks = _TOK.findall(rule)
    keys: list[str] = []
    parts = []
    for t in toks:
        tl = t.lower()
        if t in ("(", ")"):
            parts.append(t)
        elif tl in ("and", "&", "&&"):
            parts.append(" and ")
        elif tl in ("or", "|", "||"):
            parts.append(" or ")
        else:
            k = gene_key(t)
            if k not in keys:
                keys.append(k)
            parts.append(f"g[{keys.index(k)}]")
    try:
        code = compile("".join(parts), "<rule>", "eval")
    except SyntaxError as e:
        raise ValueError(f"cannot parse gene rule {rule!r}") from e
    return keys, code


def essential_sets(rules: Sequence[str]) -> dict[str, list[int]]:
    """gene -> sorted reaction indices whose rule is false once that gene (all isoforms) is deleted."""
    out: dict[str, list[int]] = {}
    for r, rule in enumerate(rules):
        c = compile_rule(rule)
        if c is None:
            continue
        keys, code = c
        for i, k in enumerate(keys):
            g = [True] * len(keys)
            g[i] = False
            if not eval(code, {"g": g}):
                out.setdefault(k, []).append(r)
    return {k: sorted(v) for k, v in out.items()}


# ---------------------------------------------------------------- LP session

class Session:
    """Warm-start HiGHS session over S v = 0, lb <= v <= ub, maximising c v.

    groups: optional list of (reaction indices, orientation s); helper column k carries D_k = s_k * sum v_R
    (row: s_k * sum v_R - D_k = 0, D_k free). A per-solve time limit is emulated with the run clock.
    """

    def __init__(self, S: sp.csc_matrix, lb: np.ndarray, ub: np.ndarray,
                 groups: Sequence[tuple[np.ndarray, float]] = (), time_limit: float = 30.0, tol: float = 1e-7):
        import highspy

        self.hs = highspy
        m, n = S.shape
        k = len(groups)
        if k:
            rows = np.concatenate([np.full(len(R), i) for i, (R, _) in enumerate(groups)])
            cols = np.concatenate([np.asarray(R, int) for R, _ in groups])
            vals = np.concatenate([np.full(len(R), float(s)) for R, s in groups])
            G = sp.csr_matrix((vals, (rows, cols)), shape=(k, n))
            A = sp.bmat([[S, None], [G, -sp.identity(k)]], format="csc")
        else:
            A = sp.csc_matrix(S)
        self.n, self.k = n, k
        self.lb = np.concatenate([lb, np.full(k, -INF)]).astype(float)
        self.ub = np.concatenate([ub, np.full(k, INF)]).astype(float)
        lp = highspy.HighsLp()
        lp.num_col_, lp.num_row_ = n + k, m + k
        lp.col_cost_ = np.zeros(n + k)
        lp.col_lower_ = np.where(np.isinf(self.lb), -highspy.kHighsInf, self.lb)
        lp.col_upper_ = np.where(np.isinf(self.ub), highspy.kHighsInf, self.ub)
        lp.row_lower_ = np.zeros(m + k)
        lp.row_upper_ = np.zeros(m + k)
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = A.indptr.astype(np.int32)
        lp.a_matrix_.index_ = A.indices.astype(np.int32)
        lp.a_matrix_.value_ = A.data.astype(float)
        lp.sense_ = highspy.ObjSense.kMaximize
        # HiGHS keeps one task scheduler per process: if another solver already started it with a different thread
        # count, run() fails with status "error". Sessions run one at a time per process, so restarting it is safe.
        highspy.Highs.resetGlobalScheduler(True)
        h = self.h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("primal_feasibility_tolerance", tol)
        h.setOptionValue("dual_feasibility_tolerance", tol)
        h.passModel(lp)
        self.time_limit = time_limit
        self.cost: dict[int, float] = {}
        self.n_solves = 0
        self.seconds = 0.0

    def helper(self, k: int) -> int:
        return self.n + k

    def set_cost(self, j: int, c: float) -> None:
        self.h.changeColCost(int(j), float(c))
        if c:
            self.cost[int(j)] = float(c)
        else:
            self.cost.pop(int(j), None)

    def clear_costs(self) -> None:
        for j in list(self.cost):
            self.set_cost(j, 0.0)

    def set_bounds(self, j: int, lo: float, hi: float) -> None:
        inf = self.hs.kHighsInf
        self.h.changeColBounds(int(j), -inf if lo == -INF else float(lo), inf if hi == INF else float(hi))

    def restore(self, idx: Iterable[int]) -> None:
        for j in idx:
            self.set_bounds(j, self.lb[j], self.ub[j])

    def _run(self) -> str:
        h = self.h
        h.setOptionValue("time_limit", float(h.getRunTime() + self.time_limit))
        t = time.perf_counter()
        h.run()
        self.seconds += time.perf_counter() - t
        self.n_solves += 1
        ms, S_ = h.getModelStatus(), self.hs.HighsModelStatus
        if ms == S_.kOptimal:
            return "optimal"
        if ms in (S_.kUnbounded, S_.kUnboundedOrInfeasible):
            return "unbounded"
        if ms == S_.kInfeasible:
            return "infeasible"
        return "error"

    def solve(self) -> tuple[str, float]:
        """(status, value); value is +inf when unbounded and nan when infeasible or failed. Anything but a clean
        optimum is re-solved once from scratch, so a warm-start artefact is never reported."""
        st = self._run()
        if st != "optimal":
            self.h.clearSolver()
            st = self._run()
        if st == "optimal":
            return st, float(self.h.getInfo().objective_function_value)
        if st == "unbounded":
            return st, INF
        return st, np.nan

    def x(self) -> np.ndarray:
        return np.asarray(self.h.getSolution().col_value)[: self.n]


# ---------------------------------------------------------------- parallel helper

_CTX: dict[str, Any] = {}


def pmap(fn: Callable, items: Sequence, nproc: int, ctx: dict[str, Any] | None = None) -> list:
    """Order-preserving map over a fork pool; ``ctx`` is visible to workers as ``protocol._CTX`` (inherited by fork,
    so large arrays are not pickled)."""
    if ctx is not None:
        _CTX.clear()
        _CTX.update(ctx)
    if nproc <= 1 or len(items) <= 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(nproc, mp_context=mp.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _chunks(seq: Sequence, n: int) -> list[list]:
    return [list(seq[i::n]) for i in range(n)] if len(seq) else []


# ---------------------------------------------------------------- wild type, capacities, eligibility

def max_growth(net: Network, lb: np.ndarray, ub: np.ndarray) -> float:
    s = Session(net.S, lb, ub)
    s.set_cost(net.biomass, 1.0)
    st, f = s.solve()
    if st != "optimal":
        raise RuntimeError(f"growth LP: {st}")
    return f


def with_growth_floor(net: Network, lb: np.ndarray, ub: np.ndarray, frac: float = 0.5) -> tuple[np.ndarray, np.ndarray, float]:
    f = max_growth(net, lb, ub)
    lb = lb.copy()
    lb[net.biomass] = frac * f
    return lb, ub, f


def _wt_worker(idx: list[int]) -> list[tuple[str, float, np.ndarray | None]]:
    net, lb, ub, keep = _CTX["net"], _CTX["lb"], _CTX["ub"], _CTX["keep"]
    s = Session(net.S, lb, ub)
    out = []
    for j in idx:
        c = net.secretion_sign(j) if j in net.ex_pos else 1.0
        s.set_cost(j, c)
        st, v = s.solve()
        out.append((st, v, s.x().copy() if (keep and st == "optimal") else None))
        s.set_cost(j, 0.0)
    return out


def wild_type_maxima(net: Network, lb: np.ndarray, ub: np.ndarray, reactions: Sequence[int], nproc: int = 12,
                     keep_solutions: bool = False) -> dict[str, Any]:
    """Maximal net secretion through each listed boundary reaction (status, value, optional optimal flux vector)."""
    reactions = [int(j) for j in reactions]
    parts = _chunks(reactions, nproc)
    res = pmap(_wt_worker, parts, nproc, dict(net=net, lb=lb, ub=ub, keep=keep_solutions))
    flat: dict[int, tuple] = {}
    for p, r in zip(parts, res):
        for j, x in zip(p, r):
            flat[j] = x
    st = np.array([flat[j][0] for j in reactions])
    val = np.array([flat[j][1] for j in reactions], float)
    sol = {j: flat[j][2] for j in reactions if flat[j][2] is not None} if keep_solutions else {}
    return {"reactions": np.array(reactions), "status": st, "W": val, "solutions": sol}


def closure_conflict(lb: np.ndarray, ub: np.ndarray, R: Iterable[int]) -> bool:
    """True when closing R (v_R = 0) contradicts a bound, e.g. the growth floor on the biomass reaction."""
    R = list(R)
    return bool(np.any(lb[R] > 0) or np.any(ub[R] < 0))


def _cap_worker(items: list[tuple[str, list[int]]]) -> list[tuple[float, float, str]]:
    net, lb, ub = _CTX["net"], _CTX["lb"], _CTX["ub"]
    s = Session(net.S, lb, ub)
    out = []
    for _, R in items:
        for r in R:
            s.set_cost(r, 1.0)
        _, zp = s.solve()
        for r in R:
            s.set_cost(r, -1.0)
        _, zm = s.solve()
        for r in R:
            s.set_cost(r, 0.0)
        if closure_conflict(lb, ub, R):
            out.append((zp, zm, "infeasible"))
            continue
        for r in R:
            s.set_bounds(r, 0.0, 0.0)
        st, _ = s.solve()
        s.restore(R)
        out.append((zp, zm, st))
    return out


@dataclass
class Defect:
    """A unique reaction set R, with the genes whose deletion removes exactly R."""

    id: str
    rxns: tuple[int, ...]
    genes: list[str]
    z: float
    s: float


def gene_capacities(net: Network, lb: np.ndarray, ub: np.ndarray, sets: dict[str, list[int]],
                    nproc: int = 12) -> dict[str, tuple[float, float, str]]:
    """gene -> (z+, z-, status of the closed-set feasibility LP); z is +inf when the direction is unbounded."""
    items = list(sets.items())
    parts = _chunks(items, nproc)
    res = pmap(_cap_worker, parts, nproc, dict(net=net, lb=lb, ub=ub))
    out = {}
    for p, r in zip(parts, res):
        for (g, _), x in zip(p, r):
            out[g] = x
    return out


def eligible_defects(sets: dict[str, list[int]], caps: dict[str, tuple[float, float, str]],
                     zmin: float = 1e-7) -> tuple[list[Defect], dict[str, str]]:
    """Unique reaction sets whose capacity is finite in both directions and positive, and whose closure is feasible.

    Returns (defects, reason per excluded gene)."""
    why: dict[str, str] = {}
    by_set: dict[tuple[int, ...], list[str]] = {}
    for g, R in sets.items():
        zp, zm, st = caps[g]
        if np.isnan(zp) or np.isnan(zm):
            why[g] = "capacity LP failed"
        elif np.isinf(zp) or np.isinf(zm):
            why[g] = "unbounded (loop)"
        elif max(zp, zm) <= zmin:
            why[g] = "no flux"
        elif st != "optimal":
            why[g] = "lethal" if st == "infeasible" else f"closure LP {st}"
        else:
            by_set.setdefault(tuple(R), []).append(g)
    defects = []
    for i, (R, genes) in enumerate(sorted(by_set.items(), key=lambda kv: (kv[0][0], kv[0]))):
        zp, zm, _ = caps[genes[0]]
        defects.append(Defect(id=f"d{i:04d}", rxns=R, genes=sorted(genes), z=float(max(zp, zm)),
                              s=1.0 if zp >= zm else -1.0))
    return defects, why


def marker_universe(net: Network, W: np.ndarray, reactions: np.ndarray, wmin: float = 1.0) -> np.ndarray:
    """Boundary reactions eligible as markers: EX_ of an extracellular metabolite, finite W >= wmin, not a free
    species, not a di- or tripeptide."""
    free = set(FREE_SPECIES.get(net.kind, ()))
    keep = []
    for j, w in zip(reactions, W):
        k = net.ex_pos[int(j)]
        met = net.ex_met[k]
        ok = (net.rxns[j].startswith(("EX_", "MAR")) and met_compartment(met) == "e" and met not in free
              and not PEPTIDE.fullmatch(met) and np.isfinite(w) and w >= wmin)
        if ok:
            keep.append(int(j))
    return np.array(keep, int)


def choose_markers(net: Network, universe: np.ndarray, focus: Sequence[str], n: int, seed: int) -> tuple[np.ndarray, list[str]]:
    """Every focus metabolite present in the universe, then a seeded random draw up to n (focus order kept)."""
    by_met = {net.ex_met[net.ex_pos[int(j)]]: int(j) for j in universe}
    chosen = [by_met[m] for m in focus if m in by_met]
    rest = [int(j) for j in universe if int(j) not in set(chosen)]
    rng = np.random.default_rng(seed)
    extra = rng.choice(rest, size=max(0, min(n - len(chosen), len(rest))), replace=False).tolist() if rest else []
    missing = [m for m in focus if m not in by_met]
    return np.array(chosen + sorted(extra), int), missing
