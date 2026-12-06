"""The IEM protocol (checkIEM_WBM / performIEMAnalysis) on a one-organ toy with hand-derived optima.

Diet Phe (lb -10 after the timepoint setup) and Tyr (lb -1.5 at timepoint 1) enter the blood. The liver converts Phe
to Tyr (PAH, grRule 5053.1) and makes biomass from 1 Phe + 1 Tyr; the whole-body reaction consumes the biomass.
Tyr can leave in urine. Before the setup v_Whole ∈ [1, 2], so f = max v_Whole = 2.

Female (v_Whole ∈ [0.5, 2]):
  z = max PAH = 10 - 0.5 = 9.5;  lb(D) = 7.125
  KO: max D = 0;  max Whole = 1.5 (Tyr from the diet only)
  Phe demand  WT 10 - 7.125 - 0.5 = 2.375,  KO 9.5  (ratio 4 = 1/(1 - 0.75))
  Tyr demand  WT 1.5 + (10 - b) - b at b = 0.5 = 10.5,  KO 1.5 - 0.5 = 1
Male (v_Whole ∈ [1, 2]): z = 9, lb(D) = 6.75; Phe WT 2.25, KO 9; Tyr WT 9.5, KO 0.5.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from pku_wbm.analysis import iem
from pku_wbm.io.matlab import CbModel

METS = ["phe_L[bc]", "tyr_L[bc]", "Liver_phe_L[c]", "Liver_tyr_L[c]", "Liver_biomass_dummy_objective"]
RXNS = [  # name, stoichiometry, lb, ub, grRule
    ("Diet_EX_phe_L[d]", {"phe_L[bc]": -1}, -3, 0, ""),
    ("Diet_EX_tyr_L[d]", {"tyr_L[bc]": -1}, -1, 0, ""),
    ("Liver_EX_phe_L(e)_[bc]", {"phe_L[bc]": -1, "Liver_phe_L[c]": 1}, -1000, 1000, ""),
    ("Liver_PHETHPTOX2", {"Liver_phe_L[c]": -1, "Liver_tyr_L[c]": 1}, 0, 1000, "5053.1"),
    ("Liver_EX_tyr_L(e)_[bc]", {"Liver_tyr_L[c]": -1, "tyr_L[bc]": 1}, -1000, 1000, ""),
    ("Liver_biomass_maintenance", {"Liver_phe_L[c]": -1, "Liver_tyr_L[c]": -1, "Liver_biomass_dummy_objective": 1},
     0, 1000, ""),
    ("Whole_body_objective_rxn", {"Liver_biomass_dummy_objective": -1}, 1, 2, ""),
    ("EX_tyr_L[u]", {"tyr_L[bc]": -1}, 0, 1000, ""),
]


def toy() -> CbModel:
    mi = {m: i for i, m in enumerate(METS)}
    r, c, v = [], [], []
    for j, (_, st, *_rest) in enumerate(RXNS):
        for m, x in st.items():
            r.append(mi[m]); c.append(j); v.append(x)
    S = sp.csc_matrix((v, (r, c)), shape=(len(METS), len(RXNS)))
    return CbModel(id="toy", rxns=[x[0] for x in RXNS], mets=list(METS), S=S,
                   lb=np.array([x[2] for x in RXNS], float), ub=np.array([x[3] for x in RXNS], float),
                   c=np.zeros(len(RXNS)), b=np.zeros(len(METS)), csense=np.array(["E"] * len(METS)), osense=-1,
                   fields={"grRules": [x[4] for x in RXNS]})


EXPECTED = {
    "female": dict(z=9.5, lb=7.125, whole_ko="1.5", phe=("2.375", "9.5"), tyr=("10.5", "1")),
    "male": dict(z=9.0, lb=6.75, whole_ko="1.5", phe=("2.25", "9"), tyr=("9.5", "0.5")),
}


# warm sessions, cold sessions, and independent cold LPs (in-process and in worker processes)
MODES = {"warm": dict(warm=True), "cold": dict(warm=False), "tasks": dict(workers=1), "pool": dict(workers=2)}


@pytest.mark.parametrize("mode", list(MODES))
@pytest.mark.parametrize("sex", ["female", "male"])
def test_pku_protocol(sex, mode):
    m, f = iem.timepoint_setup(toy(), sex, 1)
    assert f == pytest.approx(2.0)
    r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L", "tyr_L", "c81crn"], causal=1, log=None, **MODES[mode])
    e = EXPECTED[sex]
    assert r.iem_rxns == ["Liver_PHETHPTOX2"]
    assert r.solution.z == pytest.approx(e["z"]) and r.solution.lb_dummy == pytest.approx(e["lb"])
    rows = {row[0]: row[1] for row in r.solution.rows}
    assert rows["IEM Rxns All obj - Disease"] == "0"
    assert rows["WB obj - Healthy"] == "ND"
    assert rows["WB obj - Disease"] == e["whole_ko"]
    table = {t[1]: (t[2], t[3]) for t in r.table}
    assert table["DM_phe_L[bc]"] == e["phe"]
    assert table["DM_tyr_L[bc]"] == e["tyr"]
    assert table["DM_c81crn[bc]"] == ("NA", "NA") and r.missing == ["DM_c81crn[bc]"]
    assert [t[0] for t in r.table] == ["5053"] * 3


def test_resume_and_whole_options():
    """Values of an interrupted run are reused (not solved again); the knockout growth LP takes its own options."""
    m, _ = iem.timepoint_setup(toy(), "female", 1)
    known = {"z": 9.5, ("Healthy", "DM_phe_L[bc]"): 123.0, ("Disease", "DM_tyr_L[bc]"): None}
    r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L", "tyr_L"], causal=1, log=None, workers=1, known=known,
                                 whole_opts=dict(method="ipm"))
    table = {t[1]: (t[2], t[3]) for t in r.table}
    assert table["DM_phe_L[bc]"] == ("123", "9.5") and table["DM_tyr_L[bc]"] == ("10.5", "NaN")
    methods = {(x["arm"], x["label"]): x["method"] for x in r.solution.lps}
    assert methods[("healthy", "max sum IEM")] == "reused" and methods[("healthy", "max DM_phe_L[bc]")] == "reused"
    assert methods[("disease", "max Whole")] == "ipm" and methods[("disease", "max DM_phe_L[bc]")] != "reused"


def test_knockout_growth_lp_at_the_time_limit():
    """A knockout max v_Whole LP that ran out of time does not mean an infeasible knockout: the biomarker rows stay."""
    m, _ = iem.timepoint_setup(toy(), "female", 1)
    known = {"z": 9.5, "whole": None, ("Disease", "DM_tyr_L[bc]"): None}
    r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L", "tyr_L"], causal=1, log=None, workers=1, known=known)
    assert {t[1]: (t[2], t[3]) for t in r.table} == {"DM_phe_L[bc]": ("2.375", "9.5"), "DM_tyr_L[bc]": ("10.5", "NaN")}
    rows = {row[0]: row[1] for row in r.solution.rows}
    assert rows["WB obj - Disease"] == "NaN" and rows["IEM Rxns All obj - Disease"] == "0"
    assert r.solution.whole_disease is None


def test_setup_without_the_growth_lp():
    """ub(v_Whole) = f is redundant (f is the maximum), so skipping the growth LP gives the same table."""
    for sex in ("female", "male"):
        m, f = iem.timepoint_setup(toy(), sex, 1, growth="skip")
        assert f is None and m.ub[m.rxn("Whole_body_objective_rxn")] == 2.0
        r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L", "tyr_L"], causal=1, log=None)
        e = EXPECTED[sex]
        assert {t[1]: (t[2], t[3]) for t in r.table} == {"DM_phe_L[bc]": e["phe"], "DM_tyr_L[bc]": e["tyr"]}
        assert {row[0]: row[1] for row in r.solution.rows}["WB obj - Disease"] == e["whole_ko"]


def test_phe_ratio_is_fixed_by_the_method():
    """KO/WT of the Phe demand is 1/(1 - min_frac) whenever all Phe supply can pass through PAH."""
    m, _ = iem.timepoint_setup(toy(), "female", 1)
    for frac in (0.5, 0.75, 0.9):
        r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L"], causal=1, min_frac=frac, log=None)
        h, d = r.solution.values["healthy"]["DM_phe_L[bc]"], r.solution.values["disease"]["DM_phe_L[bc]"]
        assert d / h == pytest.approx(1 / (1 - frac), rel=1e-6)


def test_diet_setup_scales_the_target_bound():
    m, _ = iem.diet_treatment_setup(toy(), "female", "Diet_EX_phe_L[d]", -0.25)
    assert m.lb[m.rxn("Diet_EX_phe_L[d]")] == pytest.approx(-7.5)
    assert m.lb[m.rxn("Diet_EX_tyr_L[d]")] == pytest.approx(-1.5)
    r = iem.perform_iem_analysis(m, iem.PAH, ["phe_L"], causal=1, log=None)
    assert r.table[0][2:] == ["1.75", "7"]  # WT 7.5 - 0.75*7 - 0.5 = 1.75 (z = 7); KO 7.5 - 0.5 = 7


RULES = ["5053.1", "5053.1 and 1234.1", "1234.1 and 5053.1", "5053.1 or 5053.2", "5053.1 or 999.1",
         "(5053.1) or (5053.2)", "15053.1", "5053.1 and 1.1 or 5053.2", "", "999.1"]


def test_get_rxns_from_gene():
    assert iem.get_rxns_from_gene(RULES, "5053.1", causal=1) == [0, 1, 2, 3, 7]
    assert iem.get_rxns_from_gene(RULES, "5053.1", causal=0) == [0, 1, 2, 3, 4, 7]


def test_iem_table_without_associated_reactions():
    assert iem.iem_table("5053.1", [["IEM Rxns All obj - Healthy", "0", ""]]) == [["5053", "No Rxn Assoc", "", ""]]
