"""Inborn-error-of-metabolism (IEM) knockout analysis, ported from the COBRA Toolbox and the authors' drivers.

* `get_rxns_from_gene`    getRxnsFromGene.m @109241d1a6: reactions the gene alone can catalyse
* `perform_iem_analysis`  performIEMAnalysis.m @31cb663243: biomarker demand reactions, NA handling, the table
* `check_iem_wbm`         checkIEM_WBM.m @109241d1a6: the healthy and disease LPs
* `timepoint_setup`       timepointIEMAnalysis.m (infant-WBM-paper, person 'infant'): diet overrides and the
                          whole-body bounds applied to a day model before the analysis
* `diet_treatment_setup`  IEMDietaryTreatment.m (infant-WBM-paper): the same plus one diet bound scaled

checkIEM_WBM, for one gene:

    D = Σ v(IEM reactions), added as a column (row Σ v − D = 0, D ∈ [−1e5, 1e5])
    healthy (WT):  z = max D, then lb(D) = fix(0.75·z·1e6)/1e6
    disease (KO):  IEM reactions fixed at 0 and lb(D) = 0; max D, then max v_Whole
    each biomarker demand DM_<met>[bc] (all present at (0, 1000); the current one opened to 1e5): max in WT and KO

Values are MATLAB num2str strings. |f| ≤ 1e-6 prints as 0, except in the disease biomarker rows, which print the raw
value (as the MATLAB code does). If an LP comes back infeasible, the MATLAB code retries with lb(D) = 1000 and then
lb(D) = 10 (meant as a numerical rescue for CPLEX); both retries are kept here so the outcome matches.

Every LP is solved on the fully coupled model (coupling constraints as rows). The first healthy LP uses the
session's method; with HiGHS that should be dual simplex, because its interior-point method stalls on these LPs
(the dual does not converge) and then restarts with simplex anyway. The disease arm starts from the healthy optimal
basis, and every later LP is a simplex re-solve from the previous basis, which stays valid because only the
objective and a few bounds change. Biomarker values are optimal objective values, so they do not
depend on which optimal vertex a solver returns.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import scipy.sparse as sp

from ..io.matlab import CbModel
from ..lp.container import LP, from_model
from ..lp.solvers import Solution, session
from ..matlab_compat import fix, num2str

PAH = "5053.1"
# The 29 newborn-screening metabolites of the live script (InfantWBM.mlx, section 3.5). The stored male table
# (results/3_5_Results/NBS_IEMTable_male.mat) was made with c81crn as well, after c8crn.
NBS_MARKERS = ("ala_L;arg_L;argsuc;asp_L;crn;c10crn;ttdcrn;pmtcrn;acrn;pcrn;c4crn;ivcrn;c51crn;c6crn;c8crn;"
               "citr_L;glu_L;c5dc;gly;hmcr;his_L;met_L;orn_D;phe_L;pro_L;thr_L;trp_L;tyr_L;val_L").split(";")
NBS_MARKERS_30 = NBS_MARKERS[:15] + ["c81crn"] + NBS_MARKERS[15:]
TOL = 1e-6
D_BOUND = 1e5
DM_OPEN = 1e5


# ---------------------------------------------------------------- gene → reactions

def strtok(s: str, delims: str = ".") -> str:
    """MATLAB strtok(s, delims): the first token, leading delimiters skipped."""
    i = 0
    while i < len(s) and s[i] in delims:
        i += 1
    j = i
    while j < len(s) and s[j] not in delims:
        j += 1
    return s[i:j]


def get_rxns_from_gene(gr_rules: list[str], gene: str, causal: int = 0) -> list[int]:
    """Indices (model order) of the reactions getRxnsFromGene selects.

    exact rule == gene; an AND-only rule with a term starting with gene; an OR rule whose terms are splice forms of the
    gene (all terms with causal = 1, any term otherwise); mixed rules count gene terms across the OR terms.
    """
    gene_tok = strtok(gene, ".")
    hits = []
    for i, rule in enumerate(gr_rules):
        rule = rule or ""
        if gene not in rule:
            continue
        if rule.rstrip() == gene.rstrip():
            hits.append(i)
        elif " and " in rule and " or " not in rule:
            if any(p.startswith(gene) for p in rule.split(" and ")):
                hits.append(i)
        elif " or " in rule:
            parts = rule.split(" or ")
            cnt = 0
            for p in parts:
                if " and " in p:
                    cnt += sum(strtok(a, ".").rstrip() == gene_tok for a in p.split(" and "))
                elif strtok(p, ".").rstrip() == gene_tok:
                    cnt += 1
            if (causal == 1 and cnt == len(parts)) or (causal != 1 and cnt > 0):
                hits.append(i)
    return hits


# ---------------------------------------------------------------- the LP of one analysis

@dataclass
class IEMLP:
    lp: LP
    names: list[str]          # MATLAB model.rxns after addDemandReaction (the dummy column D has no name there)
    whole: int
    dummy: int
    iem: np.ndarray           # columns of the IEM reactions
    added_mets: list[str]     # biomarker metabolites absent from the model, added as empty rows


def whole_body_index(names: list[str]) -> int:
    """find(contains(model.rxns, 'Whole')): the infant models have exactly one such reaction."""
    hits = [i for i, n in enumerate(names) if "Whole" in n]
    if len(hits) != 1:
        raise ValueError(f"expected one reaction containing 'Whole', found {[names[i] for i in hits]}")
    return hits[0]


def build_iem_lp(model: CbModel, demand_mets: list[str], iem_rxns: list[int], coupling: str = "rows") -> IEMLP:
    """The model's LP with addDemandReaction for each metabolite and checkIEM_WBM's dummy column and row."""
    lp = from_model(model, coupling=coupling)
    lp.obj[:] = 0.0
    names = list(model.rxns)
    added = sorted(set(demand_mets) - set(model.mets))  # addDemandReaction adds missing metabolites first
    if added:
        lp.add_rows(sp.csr_matrix((len(added), lp.n_cols)), 0.0, 0.0, added)
    row_of = {m: i for i, m in enumerate(model.mets)}
    row_of.update({m: lp.row_names.index(m) for m in added})
    dm = sp.csr_matrix((-np.ones(len(demand_mets)), ([row_of[m] for m in demand_mets], range(len(demand_mets)))),
                       shape=(lp.n_rows, len(demand_mets)))
    dm_names = [f"DM_{m}" for m in demand_mets]
    lp.add_cols(dm, 0.0, 1000.0, 0.0, dm_names)
    names += dm_names
    dummy = lp.add_cols(None, -D_BOUND, D_BOUND, 0.0, ["__IEM_dummy__"], k=1)[0]
    iem = np.asarray(iem_rxns, dtype=int)
    row = sp.csr_matrix((np.r_[np.ones(len(iem)), -1.0], (np.zeros(len(iem) + 1, int), np.r_[iem, dummy])),
                        shape=(1, lp.n_cols))
    lp.add_rows(row, 0.0, 0.0, ["__IEM_sum__"])
    return IEMLP(lp=lp, names=names, whole=whole_body_index(model.rxns), dummy=dummy, iem=iem, added_mets=added)


# ---------------------------------------------------------------- checkIEM_WBM

@dataclass
class IEMSolution:
    rows: list[list[str]]                      # the IEMSol cell array: label, value, note
    z: float | None = None                     # healthy max of Σ v(IEM reactions)
    lb_dummy: float | None = None
    whole_disease: float | None = None
    values: dict[str, dict[str, float]] = field(default_factory=lambda: {"healthy": {}, "disease": {}})
    lps: list[dict] = field(default_factory=list)


class _Arm:
    """One solver session (healthy or disease) with logging. The first solve uses the session's method unless a basis
    from another arm is given; later solves are simplex re-solves from the previous basis."""

    def __init__(self, name: str, lp: LP, solver: str, warm: bool, log: Callable | None, out: list, basis=None,
                 **opts):
        self.name, self.solver, self.warm, self.log, self.out, self.opts = name, solver, warm, log, out, opts
        self.lp = lp
        self.sess = session(lp, solver, **opts)
        self.n_solves = 0
        if warm and basis is not None and self.sess.set_basis(basis):
            self.sess.use_simplex()

    def solve(self, label: str) -> Solution:
        if not self.warm and self.n_solves:  # cold: a fresh session per LP, same bounds and objective
            self.sess = session(self.sess.lp, self.solver, **self.opts)
        sol = self.sess.solve()
        self.n_solves += 1
        rec = dict(arm=self.name, label=label, status=sol.status, raw_status=sol.raw_status,
                   objective=sol.objective, seconds=round(sol.seconds, 2), method=sol.method)
        self.out.append(rec)
        if self.log:
            self.log(f"  {self.name:7s} {label:28s} {sol.status:10s} {sol.objective!s:>22} {sol.seconds:7.1f}s "
                     f"{sol.method}")
        if self.warm and self.n_solves == 1:
            self.sess.use_simplex()
        return sol

    def maximise(self, j: int) -> None:
        obj = np.zeros(self.sess.lp.n_cols)
        obj[j] = 1.0
        self.sess.set_objective(obj, True)

    def bounds(self, idx, lb, ub) -> None:
        self.sess.set_col_bounds(idx, lb, ub)


def _value(sol: Solution, j: int) -> float:
    return float(sol.x[j])


def _zeroed(f: float) -> float:
    return 0.0 if abs(f) <= TOL else f


def check_iem_wbm(prob: IEMLP, biomarker_rxns: list[str], min_frac: float = 0.75, solver: str = "highs",
                  warm: bool = True, log: Callable | None = print, **opts) -> IEMSolution:
    lp, D, W = prob.lp, prob.dummy, prob.whole
    res = IEMSolution(rows=[["IEM Rxns All obj - Healthy", "", ""]])
    wt = _Arm("healthy", lp.copy(), solver, warm, log, res.lps, **opts)
    wt.maximise(D)
    sol = wt.solve("max sum IEM")
    if not sol.ok:
        return res
    z = _value(sol, D)
    res.z = z
    res.rows[0][1] = num2str(z)
    if abs(z) <= TOL:
        return res
    lb_d = float(fix(min_frac * z * 1e6) / 1e6)
    res.lb_dummy = lb_d
    wt.bounds(D, lb_d, D_BOUND)

    ko_lp = wt.sess.lp.copy()  # modelIEM = model, then lb(D) = 0 and the IEM reactions closed
    ko_lp.col_lb[D] = 0.0
    ko_lp.col_lb[prob.iem] = 0.0
    ko_lp.col_ub[prob.iem] = 0.0
    # the healthy optimal basis stays dual feasible here (same objective, other bounds): dual simplex from it
    ko = _Arm("disease", ko_lp, solver, warm, log, res.lps, basis=wt.sess.get_basis() if warm else None, **opts)
    ko.maximise(D)
    sol = ko.solve("max sum IEM")
    res.rows.append(["IEM Rxns All obj - Disease", num2str(_zeroed(_value(sol, D))) if sol.ok else "NaN", ""])
    res.rows.append(["WB obj - Healthy", "ND", ""])
    if not sol.ok:
        return res
    ko.maximise(W)
    sol = ko.solve("max Whole")
    res.whole_disease = _value(sol, W) if sol.ok else None
    res.rows.append(["WB obj - Disease", num2str(_zeroed(_value(sol, W))) if sol.ok else "NaN",
                     "1" if sol.ok else sol.status])
    if not sol.ok:
        return res

    names = prob.names
    for rxn in biomarker_rxns:
        if rxn not in names:
            res.rows.append([f"Healthy:{rxn}", "NA", "Healthy - Reported:non reported"])
            res.rows.append([f"Disease:{rxn}", "NA", "Disease - Reported:non reported"])
            continue
        j = names.index(rxn)                                        # changeObjective: first exact match
        pre = np.array([i for i, n in enumerate(names) if n.startswith(rxn)], int)  # strmatch: prefix
        for arm, label, d_lb in ((wt, "Healthy", lb_d), (ko, "Disease", 0.0)):
            lb0, ub0 = arm.sess.lp.col_lb[pre].copy(), arm.sess.lp.col_ub[pre].copy()
            arm.bounds(pre, lb0, DM_OPEN)
            arm.maximise(j)
            sol = arm.solve(f"max {rxn}")
            for rescue in (1000.0, 10.0):  # MATLAB: origStat == 3 (infeasible) -> lb(D) = 1000, then 10
                if sol.status != "infeasible":
                    break
                arm.bounds(D, rescue, D_BOUND)
                sol = arm.solve(f"max {rxn} lb(D)={rescue:g}")
            arm.bounds(D, d_lb, D_BOUND)
            arm.bounds(pre, lb0, ub0)
            if sol.ok:
                f = _value(sol, j)
                res.values[label.lower()][rxn] = f
                text = num2str(_zeroed(f)) if label == "Healthy" else num2str(f)
            else:
                res.values[label.lower()][rxn] = float("nan")
                text = "NaN"
            res.rows.append([f"{label}:{rxn}", text, "Disease - Reported:non reported"])
    return res


# ---------------------------------------------------------------- performIEMAnalysis

@dataclass
class IEMResult:
    gene: str
    iem_rxns: list[str]
    biomarker_rxns: list[str]
    missing: list[str]
    solution: IEMSolution
    table: list[list[str]]


def perform_iem_analysis(model: CbModel, gene: str, markers: list[str], compartments=("[bc]",), urine: bool = False,
                         min_frac: float = 0.75, causal: int = 0, solver: str = "highs", warm: bool = True,
                         log: Callable | None = print, **opts) -> IEMResult:
    """performIEMAnalysis for one row of geneMarkerList (gene, 'met1;met2;...')."""
    demand_mets, biomarkers, missing = [], [], []
    for m in markers:
        for comp in compartments:
            met = f"{m}{comp}"
            demand_mets.append(met)
            biomarkers.append(f"DM_{met}")
            if not any(met in x for x in model.mets):  # contains(modelO.mets, met)
                missing.append(f"DM_{met}")
    if urine:
        biomarkers += [re.sub(r"\[bc\]", "[u]", b.replace("DM_", "EX_")) for b in biomarkers]

    gr = model.str_field("grRules")
    if gr is None:
        raise ValueError("model has no grRules")
    iem = get_rxns_from_gene(gr, gene, causal)  # demand reactions have empty rules, so the model's are enough
    prob = build_iem_lp(model, demand_mets, iem)
    if log:
        log(f"{model.id}: gene {gene}: {len(iem)} IEM reactions, {len(biomarkers)} biomarkers, "
            f"missing {missing or 'none'}; LP {prob.lp.n_rows} x {prob.lp.n_cols}")
    sol = check_iem_wbm(prob, biomarkers, min_frac, solver, warm, log, **opts)
    for miss in missing:
        for row in sol.rows:
            if miss in row[0]:
                row[1] = "NA"
    return IEMResult(gene=gene, iem_rxns=[model.rxns[i] for i in iem], biomarker_rxns=biomarkers, missing=missing,
                     solution=sol, table=iem_table(gene, sol.rows))


def iem_table(gene: str, rows: list[list[str]]) -> list[list[str]]:
    """The IEMTable rows of one gene: gene, biomarker, healthy value, disease value."""
    name = re.sub(r"_(\d)", "", ("G_" + gene.replace(".", "_")).replace("G_", ""))
    if len(rows) < 5:
        return [[name, "No Rxn Assoc", "", ""]]
    out: list[list[str]] = []
    current = None
    for label, value, *_ in rows[4:]:
        if "Healthy" in label:
            current = [name, label.replace("Healthy:", ""), value, ""]
        elif "Disease" in label and current is not None:
            current[3] = value
            out.append(current)
            current = None
    return out


# ---------------------------------------------------------------- the authors' drivers

def _set_lb(model: CbModel, rxn: str, value: float) -> None:
    """model.lb(ismember(model.rxns, rxn)) = value (every reaction of that name; none if absent)."""
    for i, r in enumerate(model.rxns):
        if r == rxn:
            model.lb[i] = value


def max_whole(model: CbModel, solver: str = "highs", **opts) -> Solution:
    """optimizeCbModel(model, 'max') with Whole as the objective, on the fully coupled LP."""
    lp = from_model(model, coupling="rows")
    lp.obj[:] = 0.0
    lp.obj[whole_body_index(model.rxns)] = 1.0
    lp.maximize = True
    return session(lp, solver, **opts).solve()


def _copy_model(model: CbModel) -> CbModel:
    import copy
    new = copy.copy(model)
    new.lb, new.ub, new.c = model.lb.copy(), model.ub.copy(), model.c.copy()
    return new


def timepoint_setup(model: CbModel, sex: str, timepoint: int, solver: str = "highs", tyr_lb: float = -1.5,
                    **opts) -> tuple[CbModel, float]:
    """timepointIEMAnalysis, person 'infant': Diet_EX_phe_L[d] lb −10; on timepoint 1 Diet_EX_tyr_L[d] lb −1.5
    (`tyr_lb`, for the sweep); males Diet_EX_xyl_D[d] lb −1; f = max v_Whole; then v_Whole ∈ [1, f] (male) or
    [0.5, f] (female). The caller builds the model: the authors' driver builds infantWBM(sex, i) with the loop index
    i, not the timepoint (discrepancy register B2)."""
    m = _copy_model(model)
    _set_lb(m, "Diet_EX_phe_L[d]", -10)
    if timepoint == 1:
        _set_lb(m, "Diet_EX_tyr_L[d]", tyr_lb)
    return _whole_bounds(m, sex, solver, **opts)


def diet_treatment_setup(model: CbModel, sex: str, target: str, percent: float, solver: str = "highs",
                         tyr_lb: float = -1.5, **opts) -> tuple[CbModel, float]:
    """IEMDietaryTreatment: Phe lb −10, Tyr lb −1.5, males xyl_D lb −1, lb(target) ·= (1 + percent); f = max v_Whole;
    then v_Whole ∈ [0.5, f] (female) or [1, f] (male)."""
    m = _copy_model(model)
    _set_lb(m, "Diet_EX_phe_L[d]", -10)
    _set_lb(m, "Diet_EX_tyr_L[d]", tyr_lb)
    if sex == "male":
        _set_lb(m, "Diet_EX_xyl_D[d]", -1)
    for i, r in enumerate(m.rxns):
        if r == target:
            m.lb[i] = m.lb[i] * (1 + percent)
    return _whole_bounds(m, sex, solver, xyl=False, **opts)


def _whole_bounds(m: CbModel, sex: str, solver: str, xyl: bool = True, **opts) -> tuple[CbModel, float]:
    if sex == "male" and xyl:
        _set_lb(m, "Diet_EX_xyl_D[d]", -1)
    sol = max_whole(m, solver, **opts)
    if not sol.ok:
        raise RuntimeError(f"max Whole: {sol.status}")
    w = whole_body_index(m.rxns)
    f = float(sol.objective)
    m.lb[w] = 1.0 if sex == "male" else 0.5
    m.ub[w] = f
    m.c[:] = 0.0
    m.c[w] = 1.0
    return m, f


def relative_change(table: list[list[str]]) -> dict[str, float]:
    """(disease − healthy) / healthy per biomarker, as the live script plots it (NaN where either is not a number)."""
    out = {}
    for _, rxn, h, d in table:
        try:
            hv, dv = float(h), float(d)
            out[rxn] = (dv - hv) / hv if hv != 0 else float("nan")
        except ValueError:
            out[rxn] = float("nan")
    return out


def table_rows(results: list[IEMResult]) -> list[list[str]]:
    return [row for r in results for row in r.table]


def timing(res: IEMSolution) -> str:
    secs = [r["seconds"] for r in res.lps]
    return f"{len(secs)} LPs, {sum(secs):.0f}s (first {secs[0] if secs else 0:.0f}s, rest median " \
           f"{np.median(secs[1:]) if len(secs) > 1 else 0:.1f}s)"


__all__ = ["PAH", "NBS_MARKERS", "NBS_MARKERS_30", "get_rxns_from_gene", "build_iem_lp", "check_iem_wbm",
           "perform_iem_analysis", "iem_table", "timepoint_setup", "diet_treatment_setup", "max_whole",
           "relative_change", "IEMResult", "IEMSolution"]
