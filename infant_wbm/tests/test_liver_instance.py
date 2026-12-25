"""The liver instance: tables, exact algebra, corrections, functions, inborn errors, HepG2 and the frozen v0 and v1."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pku_wbm import campaign_io
from pku_wbm.liver import acceptance, bounds, build, hepg2, linalg, model
from pku_wbm.paths import raw_dir

CONDITIONS = ("healthy", "mild", "pku")
has_model = pytest.mark.skipif(not (raw_dir() / "Human-GEM-2.2.0").exists(), reason="Human-GEM 2.2.0 is not on disk")
has_v0 = pytest.mark.skipif(not (campaign_io.instance_dir("v0") / "INSTANCE.json").exists(), reason="no instance v0")
has_v1 = pytest.mark.skipif(not (campaign_io.instance_dir("v1") / "INSTANCE.json").exists(), reason="no instance v1")


# ---------------------------------------------------------------- tables

def test_every_correction_has_equation_reason_and_source():
    table = pd.read_csv(model.CORRECTIONS, dtype=str, keep_default_na=False)
    assert (table[["id", "kind", "equation", "reads", "reason", "source"]] != "").all().all()
    assert set(table["kind"]) == {"test", "authors", "energy", "judgement"}
    assert set(table["since"]) <= set(model.STAGES)
    first = table[(table["since"] == "v0") & table["versions"].str.contains("2.2.0", regex=False)]
    assert first["kind"].value_counts().to_dict() == {"authors": 61, "test": 30, "energy": 13, "judgement": 4}
    assert not table.duplicated(["id", "versions"]).any()
    assert ((table["lb"] != "") | (table["ub"] != "")).all()


def test_every_bound_has_unit_source_and_status():
    table = pd.read_csv(bounds.BOUNDS)
    assert table[["reaction", "name", "condition", "positive", "unit", "status", "source"]].notna().all().all()
    assert set(table["status"]) == {"measured", "judgement"}
    assert set(table["positive"]) == {"uptake", "release", "forward"}
    assert not table.duplicated(["reaction", "condition", "since"]).any()
    assert (table["mean"].notna() == table["sd"].notna()).all()
    ranged = table.dropna(subset=["min", "max"])
    assert (ranged["min"] <= ranged["max"]).all()


@pytest.mark.parametrize("condition,measured", [("healthy", 23), ("mild", 20), ("pku", 22)])
def test_measured_fluxes_lie_in_their_range(condition, measured):
    table = bounds.read_bounds(condition, "v0")
    assert table.index.is_unique
    known = table[table["mean"].notna()]
    assert len(known) == measured and (known["sd"] > 0).all()
    assert (known["mean"] >= known["min"]).all() and (known["mean"] <= known["max"]).all()


def test_a_flux_left_out_is_free_up_to_its_ceiling():
    table = bounds.read_bounds("healthy", "v1")
    measured = table.index[table["mean"].notna()]
    assert len(measured) == 23
    for rid in measured:
        row, old = bounds.without_measurement(table, [rid]).loc[rid], table.loc[rid]
        assert np.isnan(row["mean"]) and np.isnan(row["sd"])
        if old["positive"] == "uptake":
            assert -1.0e3 < row["min"] < old["min"] and row["max"] == 0  # more than was measured, and not without end
        else:
            assert row["min"] == 0 and row["max"] == bounds.CAP
    with pytest.raises(ValueError, match="not measured"):
        bounds.without_measurement(table, ["MAR09083"])


def test_units_of_the_table():
    table = bounds.read_bounds("healthy", "v0")
    assert table.loc["MAR09048", "mean"] == pytest.approx(-2.0 * 0.148148, rel=1e-5)  # 1 mmol/min = 0.148 mmol/gDW/h
    assert table.loc["MAR09438", "mean"] == pytest.approx(242 * 1.7284e-4, rel=1e-4)  # 1 umol/kg/h = 1.73e-4
    assert table.loc["MAR09730", "mean"] == pytest.approx(10 / 69000 * 1000 / 24 / 405)  # g/day of albumin
    assert table.loc["MAR04145", "mean"] == pytest.approx(0.43 * 0.06 / 0.27)
    assert table.loc["MAR09066", "min"] == pytest.approx(-0.25 * 1.5 * 0.114 * 60 / 405)  # arginine, 114 uM
    assert bounds.read_bounds("pku", "v0").loc["MAR08539", "mean"] < 0.2 * table.loc["MAR08539", "mean"]


def test_a_person_has_the_same_scores_every_time():
    first, again, other = bounds.person_scores(3, "v0"), bounds.person_scores(3, "v0"), bounds.person_scores(4, "v0")
    assert first == again != other
    assert len(first) == 23 and list(first) == sorted(first)
    everyone = np.array([list(bounds.person_scores(k, "v0").values()) for k in range(200)])
    assert np.abs(everyone).max() == 2.0 and abs(everyone.mean()) < 0.05


@pytest.mark.parametrize("rule,absent,holds", [
    ("A and (B or C)", {"B"}, True), ("A and (B or C)", {"B", "C"}, False), ("A or B and C", {"A", "C"}, False),
    ("A", {"A"}, False), ("(A and B) or (C and D)", {"A"}, True)])
def test_gene_rules(rule, absent, holds):
    assert bounds.rule_holds(rule, absent) is holds


# ---------------------------------------------------------------- algebra on a small network

def toy():
    """in -> A; A -> B; B -> A; B -> out; C <-> D; D -> C; E -> (dead end)."""
    S = np.array([[1, -1, 1, 0, 0, 0, 0], [0, 1, -1, -1, 0, 0, 0], [0, 0, 0, 0, -1, 1, 0], [0, 0, 0, 0, 1, -1, 0],
                  [0, 0, 0, 0, 0, 0, -1]], dtype=float)
    return sp.csc_matrix(S), np.array([0, 0, 0, 0, -9, 0, -9.0]), np.array([5, 9, 9, 9, 9, 9, 9.0])


def test_movable_null_space_and_blocked():
    S, lb, ub = toy()
    assert linalg.movable(S, lb, ub).tolist() == [True] * 7  # reversible fluxes are left to the balances
    dimension, moves = linalg.null_space(S)
    assert dimension == 3 and moves.tolist() == [True] * 6 + [False]
    ub[3] = 0  # nothing leaves: only the two loops remain
    assert linalg.movable(S, lb, ub).tolist() == [False, True, True, False, True, True, True]
    assert bounds.close_blocked(S, lb, ub) == (2, 1) and lb[6] == ub[6] == 0


def test_null_space_reads_decimals_exactly():
    S = sp.csc_matrix(np.array([[0.1, 0.2, -0.3], [0.3, 0.6, -0.9]]))
    assert linalg.null_space(S)[0] == 2  # the second row is three times the first one, as decimals


def test_room():
    S, lb, ub = toy()
    lb[0], lb[3] = 2, 3  # in = out, in [2, 5] and [3, 9]: the best common slack is at the largest feasible flux
    assert 0 < linalg.room(S, lb, ub) < 1
    lb[3], ub[3] = 6, 9
    assert linalg.room(S, lb, ub) < 0


def test_nearest_moves_the_least_certain_value():
    S, lb, ub = toy()
    value = bounds.nearest(S, lb, ub, np.array([0, 3]), np.array([2.0, 4.0]), np.array([0.1, 1.0]))
    assert value == pytest.approx([2.0, 2.0])


# ---------------------------------------------------------------- the corrected model

@pytest.fixture(scope="module")
def raw():
    return model.load_model("2.2.0")


@pytest.fixture(scope="module")
def fixed(raw):
    return model.corrected(raw, "v0")


@pytest.fixture(scope="module")
def liver22(fixed):
    return model.liver(fixed, "v0")


@has_model
@pytest.mark.data
def test_size_and_log(raw, fixed, liver22):
    assert raw.S.shape == (8349, 12677) and liver22.S.shape == (8353, 12683)
    changed = (raw.reactions["lb"] != fixed.reactions["lb"]) | (raw.reactions["ub"] != fixed.reactions["ub"])
    assert changed.sum() == len(fixed.corrections) == 108
    assert set(raw.reactions["id"][changed]) == set(fixed.corrections["id"])
    assert liver22.rows["kind"].eq("total").sum() == 4 and liver22.reactions["added"].sum() == 6
    assert not liver22.reactions["exchange"][liver22.reactions["added"]].any()


@has_model
@pytest.mark.data
def test_a_changed_equation_stops_the_corrections(raw):
    reactions = raw.reactions.copy()
    j = raw.index["MAR07968"]
    left, right = reactions.at[j, "equation"].split(" => ")
    reactions.at[j, "equation"] = f"{right} => {left}"
    with pytest.raises(ValueError, match="MAR07968 is written differently"):
        model.corrected(replace(raw, reactions=reactions), "v0")


@pytest.mark.skipif(not (raw_dir() / "Human-GEM").exists(), reason="Human-GEM 2.1.1 is not on disk")
@pytest.mark.data
def test_the_same_table_corrects_the_previous_release():
    old = model.corrected(model.load_model("2.1.1"), "v0")
    assert len(old.corrections) == 117
    assert not any(acceptance.impossible_conversions(old).values())


@has_model
@pytest.mark.data
def test_energy_rows_follow_from_the_energies_of_the_release(raw):
    table = model.read_corrections("v0")
    rows = table[table["versions"].str.contains("2.2.0", regex=False)].set_index("id")
    energy = rows[rows["kind"] == "energy"]
    found = {r: q[0] for r, q in model.energy_directions(raw).items() if r not in rows.index or r in energy.index}
    assert found == {r: 1 if lb == 0 else -1 for r, lb in energy["lb"].items()}


@has_model
@pytest.mark.data
def test_impossible_conversions(raw, liver22):
    before, after = acceptance.impossible_conversions(raw), acceptance.impossible_conversions(liver22)
    assert sum(t > 0 for t in before.values()) == 7 and len(after) == 9
    assert not any(after.values())


@has_model
@pytest.mark.data
@pytest.mark.parametrize("which,total", [("Essential", 57), pytest.param("Full", 265, marks=pytest.mark.slow)])
@pytest.mark.parametrize("stage", model.STAGES)
def test_functions(raw, stage, which, total):
    assert acceptance.functions(model.corrected(raw, stage), which, processes=3) == (total, total, [])


@has_model
@pytest.mark.data
def test_a_broken_model_fails_functions(fixed):
    reactions = fixed.reactions.copy()
    reactions.loc[reactions["id"] == model.ATP_SYNTHASE, ["lb", "ub"]] = 0.0
    passed, total, failed = acceptance.functions(replace(fixed, reactions=reactions), "Essential", processes=3)
    assert passed < total and any("xidative phosphorylation" in name for name in failed)


@has_model
@pytest.mark.data
def test_inborn_errors(liver22):
    lost = {error for error, what in acceptance.inborn_errors(liver22, "v0", processes=3).items() if what}
    assert lost >= {"PCK1+PCK2", "FBP1", "CPS1", "OTC", "ASS1", "ASL", "SLC25A15", "HMGCL", "ETFDH", "APOB"}


@has_model
@pytest.mark.data
def test_second_curation_pass(raw):
    """v1: two more errors stop the liver, and the carnitine shuttle can only be replaced by peroxisomes."""
    network = model.liver(model.corrected(raw, "v1"), "v1")
    assert not any(acceptance.impossible_conversions(network).values())
    lost = {error for error, what in acceptance.inborn_errors(network, "v1", processes=3).items() if what}
    assert lost >= {"PCK1+PCK2", "PC", "FBP1", "CPS1", "OTC", "ASS1", "ASL", "SLC25A15", "HMGCS2", "HMGCL", "ETFDH", "APOB"}
    reactions = network.reactions.copy()
    reactions.loc[reactions["id"] == "MAR20114", ["lb", "ub"]] = 0.0  # FADH2 of the peroxisome to O2
    without = replace(network, reactions=reactions)
    assert acceptance.lost_functions(without, "", "v1") == []
    for error in ("CPT1A", "CPT2", "SLC25A20"):
        assert acceptance.lost_functions(without, error, "v1") == ["NEFA blood pool in"]


@has_model
@pytest.mark.data
def test_the_liver_store_lets_the_mean_vldl_fit(raw):
    """With VLDL held at its measured mean, no other measured flux of the healthy liver moves by 1 sd; without the store, NEFA does by 3."""
    network = model.liver(model.corrected(raw, "v1"), "v1")
    table = bounds.read_bounds("healthy", "v1")
    target = table[table["mean"].notna()]
    columns = np.array([network.index[r] for r in target.index])
    vldl, store = network.index["MAR09049"], network.index["LIV_VSTORE"]

    def scores(with_store):
        lb, ub = bounds.table_bounds(network, table)
        bounds.close_unexpressed(network, lb, ub)
        ub[store] = ub[store] if with_store else 0.0
        bounds.close_blocked(network.S, lb, ub)
        lb[vldl] = target["mean"]["MAR09049"]
        value = bounds.nearest(network.S, lb, ub, columns, target["mean"].to_numpy(), target["sd"].to_numpy())
        return ((value - target["mean"]) / target["sd"]).abs()

    assert scores(True).max() < 1 < 3 < scores(False)["MAR09033"]


@pytest.mark.skipif(not (raw_dir() / "HepG2_exchange").exists(), reason="the HepG2 rates are not on disk")
@has_model
@pytest.mark.data
def test_hepg2_rates_force_pah_to_work(fixed):
    network = hepg2.cell(fixed)
    lb, ub, info = hepg2.cell_bounds(network, "healthy")
    low, high = info["pah_range"]
    assert 5.1e-3 < low < high < 5.8e-3
    assert info["inputs"]["z"].abs().max() < 1.96 and len(info["inputs"]) == 24
    pah = network.index[hepg2.PAH]
    ub[pah] = 0.03 * low  # with the measured tyrosine interval, a cell without PAH has no solution
    assert linalg.room(network.S, lb, ub) < 0


# ---------------------------------------------------------------- the frozen instance

@has_v0
@pytest.mark.data
@pytest.mark.parametrize("condition", CONDITIONS)
def test_v0_numbers(condition):
    case = campaign_io.load_case("v0", f"avg_{condition}")
    assert (case.info["dimension"], case.info["closed_by_genes"], case.info["blocked"]) == (2758, 421, 1695)
    assert linalg.room(case.S, case.lb, case.ub) > 0.1
    kept = np.flatnonzero(linalg.movable(case.S, case.lb, case.ub))
    dimension, moves = linalg.null_space(case.S[:, kept])
    assert dimension == 2758 and moves.all()
    inputs = campaign_io.load_inputs("v0").set_index(["case", "reaction"]).loc[f"avg_{condition}"]
    J = [case.network.index[r] for r in inputs.index]
    assert np.all(case.lb[J] <= inputs["value"] + 1e-12) and np.all(case.ub[J] >= inputs["value"] - 1e-12)


@has_v0
@has_model
@pytest.mark.data
def test_v0_can_be_rebuilt():
    networks, limits, cases, inputs = build.build("v0", processes=3)
    stored = campaign_io.load_network("v0", "liver22")
    assert abs(networks["liver22"].S - stored.S).max() == 0
    assert networks["liver22"].reactions["id"].tolist() == stored.reactions["id"].tolist()
    assert list(limits) == campaign_io.load_cases("v0")["case"].tolist()
    for name, (lb, ub) in limits.items():
        case = campaign_io.load_case("v0", name)
        assert np.allclose(lb, case.lb, rtol=1e-6, atol=1e-11) and np.allclose(ub, case.ub, rtol=1e-6, atol=1e-11)


@has_v1
@pytest.mark.data
def test_v1_holds_every_case_of_the_campaign():
    from pku_wbm import campaign

    cases, inputs = campaign_io.load_cases("v1").set_index("case"), campaign_io.load_inputs("v1")
    named = {name for group in campaign.load_config()["sampling"]["groups"].values()
             for pattern in (group["cases"] if isinstance(group["cases"], list) else [group["cases"]])
             for name in campaign.expand(pattern) if "*" not in name}
    left_out = {c for c in cases.index if c.startswith("loo_")}
    assert set(cases.index) == named | left_out and len(named) == 53 and len(left_out) == 23
    assert cases["room"].min() > 0.05
    ours = cases[(cases["network"] == "liver22") & ~cases.index.str.startswith("nogenes")]
    assert set(ours["dimension"]) == {2722} and set(ours["closed_by_genes"]) == {421}
    listed = inputs.groupby("case")["reaction"].agg(set)
    assert set(listed.index) == set(cases.index)
    for case in left_out:  # every measured flux but the one to predict
        assert listed["avg_healthy"] - listed[case] == {case.removeprefix("loo_")}


@has_v1
@pytest.mark.data
def test_v1_leaves_the_predicted_flux_free():
    healthy = campaign_io.load_case("v1", "avg_healthy")
    for case in (c for c in campaign_io.load_cases("v1")["case"] if c.startswith("loo_")):
        body, j = campaign_io.load_case("v1", case), healthy.network.index[case.removeprefix("loo_")]
        assert body.lb[j] <= healthy.lb[j] and body.ub[j] >= healthy.ub[j]
        assert body.ub[j] - body.lb[j] > 5 * (healthy.ub[j] - healthy.lb[j])


@has_v1
@pytest.mark.data
@pytest.mark.parametrize("names", [("avg_pku", "p11_healthy"), ("hepg2_pku",), ("gem211_healthy", "loo_MAR09034")])
def test_v1_can_be_rebuilt(names):
    nets, wanted = build.networks("v1"), {spec.case: spec for spec in build.specs("v1")}
    for name in names:
        lb, ub, row, _ = build._bounds(nets, "v1", wanted[name])
        frozen = campaign_io.load_case("v1", name)
        assert abs(frozen.S - nets[row["network"]].S).max() == 0
        assert np.allclose(lb, frozen.lb, rtol=1e-6, atol=1e-11) and np.allclose(ub, frozen.ub, rtol=1e-6, atol=1e-11)
