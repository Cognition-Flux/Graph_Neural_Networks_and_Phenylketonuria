"""The single-cell defect screen (pku_wbm.screen) on a toy network with optima derived by hand.

Toy: nutrients a and e (uptake <= 1 each, the cap-free medium), O2 free. Carbon c is made from a (R1 -> b -> R2, or
R3) or from e (R6 run in reverse); biomass BIO consumes c; markers m (from b) and n (from c) are secreted; L1/L2 form
a loop. Growth max = 2, floor = 1, so W_m = W_n = 1.

Defects (unique reaction sets) and their (H_m, D_m, H_n, D_n):
  T_a {9.1}           z = 1  (1, 0, 1, 0)
  R1  {1.1}           z = 1  (1, 0, 1, 1)
  R2  {2.1 or 2.2}    z = 1  (0.25, 1, 1, 1)
  R3  {3.1 and 4.1}   z = 1  (0.25, 1, 1, 1)   -> genes 3 and 4 share one defect; labels equal R2's
  R6  {6.1}, reverse  z = 1  (1, 0, 1, 0)      -> orientation s = -1; labels equal T_a's
Excluded: BIO {8.1} lethal (closing it breaks the growth floor); L1 {7.1} unbounded (loop).
"""

import numpy as np
import pytest
import scipy.sparse as sp

from pku_wbm.screen import protocol as P
from pku_wbm.screen import table as T

METS = ["a_e", "a_c", "b_c", "c_c", "m_e", "n_e", "e_e", "e_c", "x_c", "y_c", "bm_c", "o2_e"]
RXNS = [  # id, stoichiometry, lb, ub, rule
    ("EX_a_e", {"a_e": -1}, -100, 100, ""),
    ("EX_e_e", {"e_e": -1}, -100, 100, ""),
    ("EX_m_e", {"m_e": -1}, 0, 100, ""),
    ("EX_n_e", {"n_e": -1}, 0, 100, ""),
    ("EX_bm_c", {"bm_c": -1}, 0, 100, ""),
    ("EX_o2_e", {"o2_e": -1}, -100, 100, ""),
    ("T_a", {"a_e": -1, "a_c": 1}, 0, 100, "9.1"),
    ("R1", {"a_c": -1, "b_c": 1}, 0, 100, "1.1"),
    ("R2", {"b_c": -1, "c_c": 1}, 0, 100, "2.1 or 2.2"),
    ("R3", {"a_c": -1, "c_c": 1}, 0, 100, "3.1 and 4.1"),
    ("BIO", {"c_c": -1, "bm_c": 1}, 0, 100, "8.1"),
    ("T_e", {"e_e": -1, "e_c": 1}, 0, 100, ""),
    ("R6", {"c_c": -1, "e_c": 1}, -100, 100, "6.1"),
    ("T_m", {"b_c": -1, "m_e": 1}, 0, 100, ""),
    ("T_n", {"c_c": -1, "n_e": 1}, 0, 100, ""),
    ("L1", {"x_c": -1, "y_c": 1}, 0, 100, "7.1"),
    ("L2", {"y_c": -1, "x_c": 1}, 0, 100, ""),
]
EXPECTED = {  # first reaction of the set -> (genes, s, H_m, D_m, H_n, D_n)
    "T_a": (["9"], 1.0, 1.0, 0.0, 1.0, 0.0),
    "R1": (["1"], 1.0, 1.0, 0.0, 1.0, 1.0),
    "R2": (["2"], 1.0, 0.25, 1.0, 1.0, 1.0),
    "R3": (["3", "4"], 1.0, 0.25, 1.0, 1.0, 1.0),
    "R6": (["6"], -1.0, 1.0, 0.0, 1.0, 0.0),
}


def toy() -> P.Network:
    mi = {m: i for i, m in enumerate(METS)}
    r, c, v = [], [], []
    for j, (_, st, *_x) in enumerate(RXNS):
        for m, x in st.items():
            r.append(mi[m]); c.append(j); v.append(x)
    S = sp.csc_matrix((v, (r, c)), shape=(len(METS), len(RXNS)))
    return P.Network(kind="toy", rxns=[x[0] for x in RXNS], mets=list(METS), S=S,
                     lb0=np.array([x[2] for x in RXNS], float), ub0=np.array([x[3] for x in RXNS], float),
                     rules=[x[4] for x in RXNS], subsystems=[""] * len(RXNS), met_names=list(METS),
                     biomass=[x[0] for x in RXNS].index("BIO"))


def setup(cap=1.0):
    net = toy()
    lb, ub = P.cap_free_bounds(net, nutrient_cap=cap)
    lb, ub, f = P.with_growth_floor(net, lb, ub)
    return net, lb, ub, f


def test_cap_free_medium():
    net = toy()
    lb, ub = P.cap_free_bounds(net)
    j = net.rxn_index
    assert (lb[j["EX_a_e"]], ub[j["EX_a_e"]]) == (-1.0, np.inf)      # nutrient: uptake capped, secretion free
    assert lb[j["EX_o2_e"]] == -np.inf                                 # free species
    assert (lb[j["EX_m_e"]], ub[j["EX_m_e"]]) == (0.0, np.inf)        # secretion only, uncapped
    assert (lb[j["R6"]], ub[j["R6"]]) == (-np.inf, np.inf) and (lb[j["R1"]], ub[j["R1"]]) == (0.0, np.inf)
    assert list(net.ex) == [0, 1, 2, 3, 4, 5]                        # BIO has two entries: not a boundary reaction


def test_rule_parser():
    rules = ["5053.1", "2.1 or 2.2", "3.1 and 4.1", "(3.1 and 4.1) or 5.1", "ENSG01 and (ENSG02 or ENSG03)", "", "[]"]
    assert P.essential_sets(rules) == {"5053": [0], "2": [1], "3": [2], "4": [2], "ENSG01": [4]}
    with pytest.raises(ValueError):
        P.essential_sets(["1.1 and (2.1"])


def test_rule_parser_agrees_with_the_cobra_port_on_plain_rules():
    from pku_wbm.analysis import iem
    rules = [x[4] for x in RXNS]
    sets = P.essential_sets(rules)
    for g in ("1", "2", "6", "9"):
        assert sorted(iem.get_rxns_from_gene(rules, f"{g}.1", causal=1)) == sets[g]


@pytest.mark.parametrize("cap", [1.0, 10.0])
def test_capacities_eligibility_and_scale(cap):
    net, lb, ub, f = setup(cap)
    assert f == pytest.approx(2 * cap)
    sets = P.essential_sets(net.rules)
    caps = P.gene_capacities(net, lb, ub, sets, nproc=1)
    defects, why = P.eligible_defects(sets, caps)
    assert why == {"8": "lethal", "7": "unbounded (loop)"}
    got = {net.rxns[d.rxns[0]]: d for d in defects}
    assert set(got) == set(EXPECTED)
    for name, (genes, s, *_v) in EXPECTED.items():
        assert got[name].genes == genes and got[name].s == s and got[name].z == pytest.approx(cap)


@pytest.mark.parametrize("cap", [1.0, 10.0])
def test_atlas_values_and_certificates(cap, tmp_path, monkeypatch):
    net, lb, ub, f = setup(cap)
    sets = P.essential_sets(net.rules)
    defects, _ = P.eligible_defects(sets, P.gene_capacities(net, lb, ub, sets, nproc=1))
    wt = P.wild_type_maxima(net, lb, ub, net.ex, nproc=1, keep_solutions=True)
    markers = P.marker_universe(net, wt["W"], wt["reactions"])
    assert [net.rxns[j] for j in markers] == ["EX_m_e", "EX_n_e"]
    W = dict(zip(wt["reactions"].tolist(), wt["W"]))
    assert [W[j] for j in markers] == pytest.approx([cap, cap])
    conds = T.atlas_conditions(defects)
    res = T.run_conditions(net, lb, ub, conds, markers, tmp_path / "a", task_size=4, nproc=1, log=tmp_path / "log")
    A = T.atlas_arrays(res, len(defects))
    assert A["done"].all() and (A["prov_H"] > 0).all()
    for i, d in enumerate(defects):
        _, _, hm, dm, hn, dn = EXPECTED[net.rxns[d.rxns[0]]]
        assert A["H"][i] / cap == pytest.approx([hm, hn], abs=1e-9)
        assert A["D"][i] / cap == pytest.approx([dm, dn], abs=1e-9)
    assert (res["prov"] == T.CERTIFIED).any()
    # every certified value equals an explicit solve
    monkeypatch.setattr(T, "_certified", lambda c, v: False)
    res2 = T.run_conditions(net, lb, ub, conds, markers, tmp_path / "b", task_size=4, nproc=1, log=tmp_path / "log")
    assert not (res2["prov"] == T.CERTIFIED).any()
    assert np.allclose(res2["values"], res["values"], atol=1e-9)


def test_run_conditions_resumes_from_shards(tmp_path):
    net, lb, ub, f = setup()
    sets = P.essential_sets(net.rules)
    defects, _ = P.eligible_defects(sets, P.gene_capacities(net, lb, ub, sets, nproc=1))
    conds = T.atlas_conditions(defects)
    markers = [net.rxn_index["EX_m_e"], net.rxn_index["EX_n_e"]]
    r1 = T.run_conditions(net, lb, ub, conds, markers, tmp_path, task_size=2, nproc=1, log=tmp_path / "log")
    n_shards = len(list(tmp_path.glob("task_*.npz")))
    r2 = T.run_conditions(net, lb, ub, conds, markers, tmp_path, task_size=2, nproc=1, log=tmp_path / "log")
    assert len(list(tmp_path.glob("task_*.npz"))) == n_shards and "0 already" not in (tmp_path / "log").read_text().splitlines()[-1]
    assert np.array_equal(r1["values"], r2["values"], equal_nan=True)


def test_parallel_matches_serial(tmp_path):
    net, lb, ub, f = setup()
    sets = P.essential_sets(net.rules)
    defects, _ = P.eligible_defects(sets, P.gene_capacities(net, lb, ub, sets, nproc=2))
    conds = T.atlas_conditions(defects)
    markers = [net.rxn_index["EX_m_e"], net.rxn_index["EX_n_e"]]
    a = T.run_conditions(net, lb, ub, conds, markers, tmp_path / "s", task_size=2, nproc=1, log=tmp_path / "log")
    b = T.run_conditions(net, lb, ub, conds, markers, tmp_path / "p", task_size=2, nproc=2, log=tmp_path / "log")
    assert np.allclose(a["values"], b["values"], atol=1e-9)


def test_perturbation_condition_with_growth_objective(tmp_path):
    """A closure and a forcing evaluated on growth: closing R3 keeps growth 2 (a via R1-R2); forcing T_m >= 0.5 sends
    half of a to m, so growth = 2 - 0.5 = 1.5."""
    net, lb, ub, f = setup()
    j = net.rxn_index
    conds = [T.Condition(closed=(j["R3"],), markers=(net.biomass,)),
             T.Condition(forced=(j["T_m"],), s=1.0, rhs=0.5, markers=(net.biomass,))]
    res = T.run_conditions(net, lb, ub, conds, [net.biomass], tmp_path, task_size=2, nproc=1, log=tmp_path / "log")
    assert res["values"][:, 0] == pytest.approx([2.0, 1.5])


def test_groups_merge_shared_reactions_and_identical_labels():
    from pku_wbm.screen.splits import groups
    defects = [{"rxns": [0, 1]}, {"rxns": [1]}, {"rxns": [2]}, {"rxns": [3]}, {"rxns": [4]}]
    labels = np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.5], [0.5, 0.5 + 5e-5], [0.9, 0.9]])
    g = groups(defects, labels, tol=1e-4)
    assert g[0] == g[1] and g[2] == g[3] and len({g[0], g[2], g[4]}) == 3


def test_audit_catches_planted_leaks():
    from pku_wbm.screen.splits import audit
    defects = [{"rxns": [0]}, {"rxns": [0]}, {"rxns": [1]}, {"rxns": [2]}]
    labels = np.array([[0.1], [0.2], [0.3], [0.3]])
    base = {"val": [], "test_b": [], "test_c": [], "exam": [], "quarantine": []}
    with pytest.raises(AssertionError, match="share a reaction"):
        audit(defects, {"sets": {**base, "train": [0], "test_b": [1]}}, labels, 1e-4)
    with pytest.raises(AssertionError, match="training twin"):
        audit(defects, {"sets": {**base, "train": [2], "exam": [3]}}, labels, 1e-4)
    assert audit(defects, {"sets": {**base, "train": [0, 1], "test_b": [2]}}, labels, 1e-4)["passed"]


def test_decomposition_has_zero_training_mean_residual():
    from pku_wbm.screen.splits import decompose
    rng = np.random.default_rng(0)
    s = rng.normal(size=(30, 8))
    c, alpha, E = decompose(s, list(range(20)))
    assert np.allclose(E[:20].mean(axis=0), 0, atol=1e-12) and np.allclose(s, np.outer(alpha, c) + E)


def test_perturbation_sampler_respects_exclusions():
    from pku_wbm.screen import perturb
    net = toy()
    adj = perturb.reaction_adjacency(net.S, currency=[])
    allowed = np.zeros(net.n_rxns, bool)
    allowed[[net.rxn_index[r] for r in ("R1", "R2", "T_m", "T_n")]] = True
    sets = perturb.sample_sets(adj, allowed, n=20, size=(1, 3), seed=0)
    assert sets and all(allowed[list(R)].all() for R in sets)
