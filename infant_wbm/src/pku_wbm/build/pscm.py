"""Port of COBRA Toolbox `physiologicalConstraintsHMDBbased.m` @77c139adaf (the version the authors' day models were
built with: their CSF secretion bounds use CSFBloodFlowRate, which the 2020 version 855551bbb6 did not).

Each block follows the MATLAB line by line, including its quirks:
* concentrations pass through num2str -> str2num, so they carry num2str's rounding;
* when several table rows match a metabolite, the first one is used (MATLAB's cs-list assignment);
* the CSF loop runs once per organ in MATLAB but does not depend on the organ, so it runs once here;
* reactions are found by prefix (strmatch), by substring (strfind) or by exact name as in the original.

`InputData` for Type 'direct' is a list of (vmh_id, min_str, max_str) as `paper_inputs.nbs_bounds` returns.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..matlab_compat import num2str_column, str2num
from ..paths import raw_dir
from .matmodel import MatModel
from .paper_inputs import Physiology

PSCM_REF = "77c139adaf"
MIN_CONC_CONSTRAINT = 5.0
MAX_CONC_CONSTRAINT = 50.0

ORGANS_COMMON = ["Heart", "Muscle", "Lung", "Skin", "Stomach", "sIEC", "Colon", "Urinarybladder", "Retina", "Scord",
                 "Brain", "Adipocytes", "Liver", "Gall", "Kidney", "Pancreas", "Spleen", "Agland", "Thyroidgland",
                 "Pthyroidgland"]
ORGANS_SEX = {"female": ["Ovary", "Uterus", "Breast", "Cervix"], "male": ["Testis", "Prostate"]}
ORGANS_BLOOD = ["Bcells", "CD4Tcells", "Nkcells", "Monocyte", "Platelet", "RBC"]
ORGANS_EXTRA = ["BBB", "Diet", "SI", "GI", "LI", "BileDuct", "Excretion"]


def organs_list(sex: str, extended: bool = True) -> list[str]:
    """OrganLists.m: OrgansListExt (extended) or OrgansList."""
    base = ORGANS_COMMON + ORGANS_SEX[sex.lower()] + ORGANS_BLOOD
    return base + ORGANS_EXTRA if extended else base


KIDNEY_NO_SECRETION = ["Kidney_EX_na1(e)_[bc]", "Kidney_EX_hco3(e)_[bc]", "Kidney_EX_urea(e)_[bc]",
                       "Kidney_EX_k(e)_[bc]", "Kidney_EX_cl(e)_[bc]", "Kidney_EX_ca2(e)_[bc]",
                       "Kidney_EX_HC02172(e)_[bc]", "Kidney_EX_avite1(e)_[bc]"]
BBB_NO_UPTAKE_CHANGE = ["BBB_NH4[CSF]upt", "BBB_CHOL[CSF]upt", "BBB_PI[CSF]upt", "BBB_STRDNC[CSF]upt",
                        "BBB_HC00250[CSF]upt", "BBB_PYDXN[CSF]upt", "BBB_5MTHF[CSF]upt", "BBB_SO3[CSF]upt"]
CSF_NO_MIN = ["na1[csf]", "cl[csf]", "k[csf]", "h2o[csf]", "sucsal[csf]", "ca2[csf]", "ser_D[csf]"]
URINE_NO_MIN = ["EX_na1[u]", "EX_cl[u]", "EX_k[u]", "EX_ca2[u]", "EX_C05767[u]", "EX_C05770[u]", "EX_C05302[u]",
                "EX_trypta[u]", "EX_ppbng[u]", "EX_13dampp[u]", "EX_mhista[u]", "EX_tym[u]", "EX_2hyoxplac[u]",
                "EX_pmtcrn[u]", "EX_dheas[u]", "EX_34dhphe[u]", "EX_srtn[u]", "EX_gthrd[u]", "EX_pcholhep_hs[u]",
                "EX_pcholste_hs[u]", "EX_pcholn204_hs[u]", "EX_3moxtyr[u]", "EX_aldstrn[u]", "EX_tststerone[u]",
                "EX_pydxn[u]", "EX_sphgn[u]", "EX_sphings[u]", "EX_csn[u]", "EX_arab_L[u]", "EX_mma[u]",
                "EX_tsul[u]", "EX_5htrp[u]", "EX_7dhchsterol", "EX_etoh[u]", "EX_gsn[u]", "EX_5aop[u]",
                "EX_uri[u]", "EX_dad_2[u]", "EX_ocdca[u]", "EX_gua[u]", "EX_dcyt[u]", "EX_glyleu[u]",
                "EX_acald[u]", "EX_HC02191[u]"]


# ---------------------------------------------------------------- HMDB tables

@dataclass
class ConcTable:
    ids: list[str]
    min_str: list[str]
    max_str: list[str]

    def __post_init__(self):
        self.first_row: dict[str, int] = {}
        for i, v in enumerate(self.ids):
            self.first_row.setdefault(v, i)

    def lookup(self, mets: list[str], suffix: str, prefix: str = "") -> int | None:
        """First table row whose prefix+id+suffix is one of mets (find(ismember(strcat(...), ExM)), first hit)."""
        hits = [i for i, v in enumerate(self.ids) if f"{prefix}{v}{suffix}" in set(mets)]
        return hits[0] if hits else None

    def values(self, row: int) -> tuple[float, float]:
        return str2num(self.min_str[row]), str2num(self.max_str[row])


def hmdb_dir() -> Path:
    return (raw_dir() / "cobratoolbox" / PSCM_REF / "src/analysis/wholeBody/PSCMToolbox/setConstraints/inputData")


@lru_cache(maxsize=None)
def read_hmdb_table(name: str) -> ConcTable:
    """importdata of a Normal*ConcExtractedHMDB.txt, then num2str of each numeric column as the MATLAB code does."""
    lines = (hmdb_dir() / name).read_text(encoding="latin-1").splitlines()
    start = next(i for i, l in enumerate(lines) if "####" in l.split("\t")[0]) + 1
    header = lines[start].split("\t")
    vmh_col = next(i for i, h in enumerate(header) if "VMH" in h)
    ids, mins, maxs = [], [], []
    for l in lines[start + 1:]:
        if not l.strip():
            continue
        parts = l.split("\t")
        ids.append(parts[vmh_col])
        mins.append(float(parts[5]) if parts[5].strip() else np.nan)
        maxs.append(float(parts[6]) if parts[6].strip() else np.nan)
    return ConcTable(ids, num2str_column(mins), num2str_column(maxs))


# ---------------------------------------------------------------- main function

def pscm(mm: MatModel, P: Physiology, excl_list: list[str] | None = None, type_: str = "HMDB",
         input_data: list[tuple[str, str, str]] | None = None, biofluid: str | None = None,
         set_default: int = 1) -> MatModel:
    """Apply physiologicalConstraintsHMDBbased in place on mm (bounds only) and return it."""
    excl_list = list(excl_list or [])
    set_lb = 0
    sex = P.sex
    CO = P.cardiac_output
    hct = P.hematocrit
    flow = P.blood_flow_txt
    perc_col = P.blood_flow_perc_col[0 if sex == "male" else 1] - 1  # 1-based -> 0-based
    organ_col = P.blood_flow_organ_col - 1
    organs = organs_list(sex)

    def flow_row(name: str) -> int | None:
        rows = [i for i, r in enumerate(flow) if str(r[organ_col]).rstrip() == name]  # strmatch exact
        if len(rows) > 1:
            raise ValueError(f"organ {name} appears {len(rows)} times in bloodFlowData")
        return rows[0] if rows else None

    BK = float(flow[flow_row("Kidney")][perc_col])
    renal_flow = BK * CO * (1 - hct)
    gfr = renal_flow * 0.2

    if not input_data:
        type_, biofluid = "HMDB", "all"
    if type_ == "":
        type_ = "HMDB"
    bc = csf = ur = None
    if type_ == "HMDB":
        biofluid = "all"
        bc = read_hmdb_table("NormalBloodConcExtractedHMDB.txt")
        csf = read_hmdb_table("NormalCSFConcExtractedHMDB.txt")
        ur = read_hmdb_table("NormalUrineConcExtractedHMDB.txt")
    elif type_ == "direct":
        set_lb = 1
        table = ConcTable([r[0] for r in input_data], [r[1] for r in input_data], [r[2] for r in input_data])
        if biofluid == "bc":
            bc = table
        elif biofluid == "csf":
            csf = table
        elif biofluid == "u":
            ur = table
    else:
        raise ValueError(f"Type {type_!r} is not ported")

    # blood and plasma flow per organ
    plasma = np.zeros(len(organs))
    for i, organ in enumerate(organs):
        r = flow_row(organ)
        if r is not None:
            B = flow[r][perc_col]
            B = float(B) if B is not None and B != "" else None
            plasma[i] = (B if B is not None else 0.01) * CO * (1 - hct)
        elif organ == "BBB":
            B = float(flow[flow_row("Brain")][perc_col]) + float(flow[flow_row("Scord")][perc_col])
            plasma[i] = B * CO * (1 - hct)
        else:
            plasma[i] = 0.01 * CO * (1 - hct)

    # ---- blood
    if biofluid in ("bc", "all"):
        csf_upt = mm.containing("[CSF]upt")
        for i, organ in enumerate(organs):
            ExR = csf_upt if organ.startswith("BBB") else mm.prefixed(organ + "_EX_")
            for j in ExR:
                name = mm.names[j]
                if not (("[bc]" in name or "[CSF]upt" in name) and "_o2s(e)" not in name and "_h2o(e)" not in name
                        and "_H2O[CSF]upt" not in name):
                    continue
                ExM = mm.column_mets(j, +1)
                if not ExM:
                    continue
                if organ == "Kidney" and "[bcK]" not in name:
                    row = bc.lookup(ExM, "[bc]") if bc is not None else None
                    if row is None and type_ != "direct":
                        cmin, cmax = 0.0, P.mcon_default_bc
                    elif row is not None:
                        cmin, cmax = bc.values(row)
                    else:
                        continue
                    secr = 1 * (cmin / 1000) * gfr * 60 * 24 / 1000
                    if name not in set(KIDNEY_NO_SECRETION) | set(excl_list):
                        if set_lb == 1 or cmax >= MAX_CONC_CONSTRAINT:
                            mm.ub[j] = -secr
                        else:
                            mm.ub[j] = 0.0
                    else:
                        mm.ub[j] = 0.0
                    mm.lb[j] = -(1 * (cmax / 1000) * gfr * 60 * 24 / 1000)
                else:
                    row = bc.lookup(ExM, "[bc]") if bc is not None else None
                    if row is None and bc is not None:
                        row = bc.lookup(ExM, "[bc]", prefix="RBC_")
                    if row is None and set_default == 1 and type_ != "direct":
                        mcon = P.mcon_default_bc
                    elif row is not None:
                        mcon = bc.values(row)[1]
                    else:
                        continue
                    if name in BBB_NO_UPTAKE_CHANGE:
                        continue
                    if mm.lb[j] < 0:
                        if mcon > 1e-3:
                            mm.lb[j] = -1 * ((mcon / 1000) * plasma[i] * 60 * 24 / 1000)
                        else:
                            mm.lb[j] = -1 * ((1e-3 / 1000) * plasma[i] * 60 * 24 / 1000)

    # ---- CSF (MATLAB repeats this for every organ; it does not depend on the organ)
    if biofluid in ("csf", "all"):
        for j in mm.prefixed("BBB_"):
            name = mm.names[j]
            if not ("[CSF]" in name and "exp" in name and "_o2(e)" not in name and "_o2s(e)" not in name
                    and "_co2(e)" not in name):
                continue
            ExM = mm.column_mets(j, -1)
            if not ExM:
                continue
            row = csf.lookup(ExM, "[csf]") if csf is not None else None
            if row is None and type_ != "direct":
                cmin, cmax = 0.0, P.mcon_default_csf
            elif row is not None:
                cmin, cmax = csf.values(row)
            else:
                continue
            secr_min = (cmin / 1000) * P.csf_blood_flow_rate * 60 * 24 / 1000
            if set_lb == 1:
                mm.lb[j] = secr_min
            elif (cmin >= MIN_CONC_CONSTRAINT and cmax >= MAX_CONC_CONSTRAINT and not set(CSF_NO_MIN) & set(ExM)
                  and name not in excl_list):
                mm.lb[j] = secr_min
            else:
                mm.lb[j] = 0.0
            mm.ub[j] = (cmax / 1000) * P.csf_blood_flow_rate * 60 * 24 / 1000

    # ---- urine
    if biofluid in ("u", "all"):
        mw_creat = 113.1179
        cr_max = P.creatinine_ur_max * 10 / mw_creat
        cr_min = P.creatinine_ur_min * 10 / mw_creat
        no_min = set(URINE_NO_MIN) | set(excl_list)
        for j in mm.prefixed("EX_"):
            name = mm.names[j]
            if not ("[u]" in name and "_o2(e)" not in name and "_o2s(e)" not in name and "_co2(e)" not in name):
                continue
            ExM = mm.column_mets(j, -1)
            if not ExM:
                continue
            row = ur.lookup(ExM, "[u]") if ur is not None else None
            if row is None and type_ != "direct":
                cmin, cmax = P.mcon_default_ur_min, P.mcon_default_ur_max
            elif row is not None:
                cmin, cmax = ur.values(row)
            else:
                continue
            lb_u = (cmin / 1000) * cr_min * P.urine_flow_rate / 1000
            ub_u = (cmax / 1000) * cr_max * P.urine_flow_rate / 1000
            if mm.ub[j] > 0:
                if set_lb == 1:
                    mm.lb[j] = lb_u if name not in no_min else 0.0
                elif cmax >= MAX_CONC_CONSTRAINT and cmin >= MIN_CONC_CONSTRAINT and name not in no_min:
                    mm.lb[j] = lb_u
                else:
                    mm.lb[j] = 0.0
                mm.ub[j] = ub_u

    # ---- milk production closed
    milk = mm.containing("(miB)_[mi]")
    mm.lb[milk] = 0.0
    mm.ub[milk] = 0.0

    if type_ != "direct":
        literature_constraints(mm, P)
    return mm


def _guarded(mm: MatModel, rxn: str, cond, then, otherwise) -> None:
    """if cond(lb, ub): then() elseif lb > ub: otherwise() -- on all reactions named rxn (find(ismember(...)))."""
    idx = mm.all_named(rxn)
    if not idx:
        raise KeyError(f"{rxn} not in model; MATLAB would stop with an error here")
    lb, ub = mm.lb[idx[0]], mm.ub[idx[0]]
    if len(idx) > 1:
        raise ValueError(f"{rxn} is duplicated; MATLAB would compare vectors here")
    if cond(lb, ub):
        then()
    elif lb > ub:
        otherwise()


def literature_constraints(mm: MatModel, P: Physiology) -> None:
    """The reaction-specific bounds at the end of physiologicalConstraintsHMDBbased (Type ~= 'direct')."""
    cb = mm.change_bounds
    cb("EX_o2[a]", -15000, "u")
    cb("EX_o2[a]", -25000, "l")
    cb("EX_co2[a]", 15000 * 0.8, "l")
    cb("EX_co2[a]", 25000, "u")
    cb("EX_h2o[a]", 47182 * 0.8, "l")
    cb("EX_h2o[a]", 47182 * 1.2, "u")
    cb("EX_h2o[sw]", 36080 * 0.8, "l")
    cb("EX_h2o[sw]", 36080 * 1.2, "u")
    cb("EX_h2o[u]", 77711 * 0.8, "l")
    cb("EX_h2o[u]", 77711 * 1.2, "u")
    cb("Excretion_EX_h2o[fe]", 5550 * 0.8, "l")
    cb("Excretion_EX_h2o[fe]", 5550 * 1.2, "u")
    cb("Gall_H2Ot[bdG]", 1000, "u")
    cb("Liver_H2Ot[bdL]", 1000, "u")

    def per_day(rate: float, mw: float) -> float:  # mg/min/65 kg -> mmol/day for this body weight
        met = (rate * 60 * 24 * P.weight / 65) / 1000
        return met * 1000 / mw

    def zero(rxn, which):
        return lambda: mm.set_all(mm.all_named(rxn), **{which: 0.0})

    r = "Muscle_EX_glc_D(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: ub >= -0.01 * 1000 and lb <= -0.01 * 1000,
             lambda: cb(r, -0.01 * 1000, "u"), zero(r, "ub"))
    met = per_day(12.5, 89.09)
    r = "Muscle_EX_ala_L(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: lb < met * 0.80 and ub >= met * 0.8,
             lambda: (cb(r, met * 0.8, "l"), cb(r, met * 1.2, "u")), zero(r, "lb"))
    met_rbc = per_day(25, 180.16)
    r = "RBC_EX_glc_D(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: lb < -met_rbc * 1.2 and ub >= -met_rbc * 1.2,
             lambda: (cb(r, -met_rbc * 0.8, "u"), cb(r, -met_rbc * 1.2, "l")), zero(r, "ub"))
    met_brain = per_day(80, 180.16)
    r = "Brain_EX_glc_D(e)_[csf]"
    _guarded(mm, r, lambda lb, ub: lb < -met_brain * 1.20 and ub >= -met_brain * 1.2,
             lambda: (cb(r, -met_brain * 0.8, "u"), cb(r, -met_brain * 1.2, "l")), zero(r, "ub"))
    brain_weight = float(P.organ_weights[P.organ_names.index("Brain")])
    brain_o2 = (156 * 60 * 24 * brain_weight / 100) / 1000
    r = "Brain_EX_o2(e)_[csf]"
    _guarded(mm, r, lambda lb, ub: lb < -brain_o2 * 1.2 and ub >= -brain_o2 * 1.2,
             lambda: (cb(r, -brain_o2 * 1.2, "l"), cb(r, -brain_o2 * 0.7, "u")), zero(r, "ub"))
    met = per_day(12.5, 89.09)
    r = "Liver_EX_ala_L(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: lb < -met * 1.20 and ub >= -met * 1.2,
             lambda: (cb(r, -met * 0.8, "u"), cb(r, -met * 1.2, "l")), zero(r, "ub"))
    met_lg = per_day(130, 180.16)
    r = "Liver_EX_glc_D(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: lb < met_lg * 0.80 and ub >= met_lg * 0.8,
             lambda: (cb(r, met_lg * 1.2, "u"), cb(r, met_lg * 0.8, "l")), zero(r, "lb"))
    met_gl = per_day(12, 92.09)
    r = "Adipocytes_EX_glyc(e)_[bc]"
    _guarded(mm, r, lambda lb, ub: lb < met_gl * 0.80 and ub >= met_gl * 0.8,
             lambda: cb(r, met_gl * 1.2, "u"), zero(r, "lb"))
    co2 = mm.containing("EX_co2(e)_[bc]")
    names = {mm.names[k] for k in co2}
    mm.lb[[k for k in range(len(mm.names)) if mm.names[k] in names]] = 0.0
    cb("Brain_EX_co2(e)_[csf]", -10000, "l")
    cb("Liver_EX_co2(e)_[bc]", -10000, "l")
    cb("Lung_EX_co2(e)_[bc]", -10000, "l")
    cb("Kidney_EX_co2(e)_[bc]", -10000, "l")
    cb("Brain_DM_atp_c_", 0, "l")
    cb("Heart_DM_atp_c_", 6000, "l")
