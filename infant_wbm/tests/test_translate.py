"""Human-GEM translation (build/translate.py) on a one-organ toy with a hand-made Human-GEM."""

import numpy as np
import scipy.sparse as sp

from pku_wbm.build import translate as T
from pku_wbm.io.matlab import CbModel

# VMH -> MAM: a 1, b and b2 2 (merged), c 3, d 4, e 5, h PROTON; x has no counterpart; MAM00009 is not in the organ
H = T.PROTON
HG_METS = ["MAM00001c", "MAM00002c", "MAM00003c", "MAM00004c", "MAM00005c", H + "c", "MAM00009c"]
HG_RXNS = {  # MAR: (stoichiometry by MAM, lb, ub, rule)
    "MAR1": ({"MAM00001": -1, "MAM00002": 1}, 0, 1000, "ENSG1"),
    "MAR2": ({"MAM00002": -1, "MAM00003": 1}, -1000, 1000, "ENSG2 or ENSG3"),   # we write it reversed and doubled
    "MAR3": ({"MAM00001": -1, "MAM00003": 1}, 0, 1000, ""),                     # ours has an extra H+
    "MAR4": ({"MAM00003": -1, "MAM00005": -1, "MAM00004": 1}, 0, 1000, "ENSG4"),  # ours lacks e
    "MAR5": ({"MAM00003": -1, "MAM00009": 1}, 0, 1000, "ENSG5"),                # needs a metabolite the organ lacks
}
METS = ["a[bc]", "Liver_a[c]", "Liver_b[c]", "Liver_b2[c]", "Liver_c[c]", "Liver_d[c]", "Liver_e[c]", "Liver_h[c]",
        "Liver_x[c]"]
RXNS = [  # name, stoichiometry, lb, ub, rule
    ("Liver_EX_a(e)_[bc]", {"a[bc]": -1, "Liver_a[c]": 1}, -1000, 1000, ""),
    ("Liver_R1", {"Liver_a[c]": -1, "Liver_b[c]": 1}, 0, 1000, "1.1"),
    ("Liver_R2", {"Liver_c[c]": -2, "Liver_b2[c]": 2}, -1000, 1000, "2.1 or 3.1"),
    ("Liver_R3", {"Liver_a[c]": -1, "Liver_c[c]": 1, "Liver_h[c]": 1}, 0, 1000, ""),
    ("Liver_R4", {"Liver_c[c]": -1, "Liver_d[c]": 1}, 0, 1000, "4.1"),
    ("Liver_R5", {"Liver_c[c]": -1, "Liver_x[c]": 1}, 0, 1000, "5.1"),
    ("Liver_R6", {"Liver_b[c]": -1, "Liver_b2[c]": 1}, 0, 1000, "7.2 and 99.1"),
]


def _hg() -> T.HumanGEM:
    mi = {m: i for i, m in enumerate(HG_METS)}
    S = sp.lil_matrix((len(HG_METS), len(HG_RXNS)))
    for j, (st, *_rest) in enumerate(HG_RXNS.values()):
        for m, v in st.items():
            S[mi[m + "c"], j] = v
    return T.HumanGEM(version="toy", rxns=list(HG_RXNS), mets=HG_METS, S=S.tocsc(),
                      lb=np.array([x[1] for x in HG_RXNS.values()], float),
                      ub=np.array([x[2] for x in HG_RXNS.values()], float), gr_rules=[x[3] for x in HG_RXNS.values()],
                      met2mam={"a": "MAM00001", "b": "MAM00002", "b2": "MAM00002", "c": "MAM00003", "d": "MAM00004",
                               "e": "MAM00005", "h": H}, ambiguous_mets={},
                      rxn2mar={f"R{i}": [f"MAR{i}"] for i in range(1, 6)},
                      entrez2ensg={"1": "ENSG1", "2": "ENSG2", "3": "ENSG3", "4": "ENSG4", "5": "ENSG5", "7": "ENSG7"})


def _model() -> CbModel:
    mi = {m: i for i, m in enumerate(METS)}
    S = sp.lil_matrix((len(METS), len(RXNS)))
    for j, (_, st, *_rest) in enumerate(RXNS):
        for m, v in st.items():
            S[mi[m], j] = v
    return CbModel(id="toy", rxns=[x[0] for x in RXNS], mets=list(METS), S=S.tocsc(),
                   lb=np.array([x[2] for x in RXNS], float), ub=np.array([x[3] for x in RXNS], float),
                   c=np.zeros(len(RXNS)), b=np.zeros(len(METS)), csense=np.array(["E"] * len(METS)), osense=-1,
                   fields={"grRules": [x[4] for x in RXNS], "metNames": np.array(METS, dtype=object)})


def _col(m: CbModel, rxn: str) -> dict:
    c = m.S[:, m.rxn(rxn)]
    return {m.mets[i]: v for i, v in zip(c.indices, c.data)}


def test_translate_all():
    new, rep = T.translate_wbm(_model(), _hg(), replace="all", organs={"Liver"})
    assert new.mets == ["MAM00001[bc]", "Liver_MAM00001[c]", "Liver_MAM00002[c]", "Liver_MAM00003[c]",
                        "Liver_MAM00004[c]", "Liver_MAM00005[c]", f"Liver_{H}[c]", "Liver_x[c]"]
    assert rep["metabolites"]["merged_groups"] == 1 and list(new.fields["metVMHID"])[2] == "Liver_b[c];Liver_b2[c]"
    assert len(new.fields["metNames"]) == len(new.mets) == new.S.shape[0]
    cls = dict(zip(new.rxns, new.fields["rxnTranslation"]))
    assert cls == {"Liver_EX_a(e)_[bc]": "layer", "Liver_R1": "identical", "Liver_R2": "identical",
                   "Liver_R3": "protons", "Liver_R4": "replaced", "Liver_R5": "kept", "Liver_R6": "emptied"}
    assert _col(new, "Liver_R2") == {"Liver_MAM00003[c]": -2, "Liver_MAM00002[c]": 2}   # orientation and scale kept
    assert _col(new, "Liver_R3") == {"Liver_MAM00001[c]": -1, "Liver_MAM00003[c]": 1}   # Human-GEM: no H+
    assert _col(new, "Liver_R4") == {"Liver_MAM00003[c]": -1, "Liver_MAM00005[c]": -1, "Liver_MAM00004[c]": 1}
    assert _col(new, "Liver_R5") == {"Liver_MAM00003[c]": -1, "Liver_x[c]": 1}
    assert _col(new, "Liver_R6") == {}                                                  # b -> b2 after the merge
    rules = dict(zip(new.rxns, new.str_field("grRules")))
    assert rules["Liver_R1"] == "ENSG1" and rules["Liver_R2"] == "ENSG2 or ENSG3" and rules["Liver_R3"] == ""
    assert rules["Liver_R6"] == "ENSG7 and entrez:99" and rep["genes"]["unconverted_entrez"] == ["99"]
    assert list(new.fields["rxnHumanGEMID"])[1:6] == ["MAR1", "MAR2", "MAR3", "MAR4", "MAR5"]
    assert np.array_equal(new.lb, _model().lb) and new.rxns == _model().rxns


def test_translate_modes():
    for mode, r3, r4 in (("none", "kept", "kept"), ("protons", "protons", "kept")):
        new, _ = T.translate_wbm(_model(), _hg(), replace=mode, organs={"Liver"})
        cls = dict(zip(new.rxns, new.fields["rxnTranslation"]))
        assert (cls["Liver_R3"], cls["Liver_R4"]) == (r3, r4)
        assert (f"Liver_{H}[c]" in _col(new, "Liver_R3")) == (mode == "none")


def test_gate_gene():
    new, _ = T.translate_wbm(_model(), _hg(), replace="all", organs={"Liver"})
    assert T.gate_gene(new, "ENSG1", {"liver": 50.0}) == {"kept": ["Liver_R1"], "closed": []}
    assert T.gate_gene(new, "ENSG1", {"liver": 2.0}) == {"kept": [], "closed": ["Liver_R1"]}
    assert new.ub[new.rxn("Liver_R1")] == 0.0
    assert T.gate_gene(new, "ENSG2", {"liver": 0.0}) == {"kept": [], "closed": []}   # "ENSG2 or ENSG3" is not gated


def test_directions():
    hg = _hg()
    hg.lb[hg.rxn_index["MAR2"]] = 0.0          # Human-GEM: b -> c only; we write 2 c <-> 2 b, reversible
    new, rep = T.translate_wbm(_model(), hg, organs={"Liver"})
    assert rep["reactions"]["direction_differences"] == {"reversible here, irreversible in Human-GEM": 1}
    assert T.apply_human_gem_directions(new) == ["Liver_R2"]
    j = new.rxn("Liver_R2")
    assert (new.lb[j], new.ub[j]) == (-1000.0, 0.0)   # our orientation is the reverse of Human-GEM's
