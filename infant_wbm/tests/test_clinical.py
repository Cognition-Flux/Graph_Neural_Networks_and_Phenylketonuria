"""Clinical layer: the Phe/Tyr model in time and the genotype rules (no downloaded data needed)."""

from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from pku_wbm.analysis import genotype as gt
from pku_wbm.analysis.dynamics import PHE_MW, Diet, Growth, Params, PheTyrModel, milk_diet, titrate

GROWING = Growth(np.arange(0, 201), 3.3 + 0.03 * np.arange(0, 201))  # 30 g/day
NO_SINKS = dict(vmax_ta=0.0, k_urine=0.0, l0=0.0, protein_gain=0.0, neonatal_proteolysis=0.0)


def constant_diet(phe: float, tyr: float = 0.0) -> Diet:
    return Diet(phe=lambda t: phe, tyr=lambda t: tyr)


def test_constants_file_feeds_the_parameters():
    p = Params.from_csv()
    assert p.milk_phe == 46 and p.km_pah == 510 and p.accretion_ramp == 7
    assert Params.from_csv(v_dist=1.0).v_dist == 1.0


def test_mass_balance_in_a_growing_pool():
    """With every sink off, the Phe gained by the pool V·W·C is the absorbed intake, whatever the weight does."""
    p = replace(Params(), **NO_SINKS)
    m = PheTyrModel(p, GROWING, r=0.0)
    t, phe, _ = m.simulate(constant_diet(500.0), 0, 50)
    pool = p.v_dist * GROWING.w(t) * phe
    assert pool[-1] - pool[0] == pytest.approx(p.absorbed * 500.0 * 50, rel=1e-4)


def test_steady_state_matches_the_closed_form():
    """Constant weight, no PAH, transamination only: C* = Km·x / (Vmax_TA − x), x the absorbed intake per kg."""
    p = replace(Params(), k_urine=0.0, l0=0.0, vmax_ta=400.0)
    g = Growth.constant(5.0)
    m = PheTyrModel(p, g, r=0.0)
    intake = 1000.0                                     # µmol/day
    x = p.absorbed * intake / 5.0                       # µmol/kg/day
    c_star = p.km_ta * x / (p.vmax_ta - x)
    assert m.steady_phe(30.0, intake) == pytest.approx(c_star, rel=1e-6)
    t, phe, _ = m.simulate(constant_diet(intake), 30, 130, [80.0, 70.0])
    assert phe[-1] == pytest.approx(c_star, rel=1e-3)
    assert m.tolerance(30.0, c_star) == pytest.approx(intake * PHE_MW / 1000.0 / 5.0, rel=1e-6)  # mg/kg/day


def test_first_order_steady_state():
    p = replace(Params(), vmax_ta=0.0, l0=0.0, k_urine=0.5)
    m = PheTyrModel(p, Growth.constant(4.0), r=0.0)
    assert m.steady_phe(10.0, 800.0) == pytest.approx(p.absorbed * 800.0 / (0.5 * 4.0), rel=1e-6)


def test_residual_activity_orders_phe_tyr_and_tolerance():
    p = Params()
    healthy, null = PheTyrModel(p, GROWING, 1.0), PheTyrModel(p, GROWING, 0.0)
    _, phe1, tyr1 = healthy.simulate(milk_diet(p), 0, 60)
    _, phe0, tyr0 = null.simulate(milk_diet(p), 0, 60)
    assert phe0[-1] > 3 * phe1[-1] and tyr0[-1] < tyr1[-1]
    assert (phe1 > 0).all() and (tyr0 > 0).all()
    tol = [PheTyrModel(p, GROWING, r).tolerance(60.0) for r in (0.0, 0.02, 0.1, 0.5, 1.0)]
    assert tol == sorted(tol) and tol[0] > 0


def test_pah_flux_becomes_tyrosine():
    """The hydroxylation flux leaves the Phe balance and enters the Tyr balance unchanged."""
    m = PheTyrModel(Params(), GROWING, 0.3)
    with_pah = np.array(m.rhs(40.0, [300.0, 60.0], constant_diet(0.0)))
    without = np.array(m.with_(r=0.0).rhs(40.0, [300.0, 60.0], constant_diet(0.0)))
    assert with_pah[0] - without[0] == pytest.approx(-(with_pah[1] - without[1]))
    assert with_pah[1] > without[1]


def test_titration_ends_inside_the_target():
    p = Params()
    m = PheTyrModel(p, GROWING, 0.0)
    _, phe, _, checks = titrate(m, 7.0, 150.0, [1200.0, 50.0])
    assert checks[0][2] == 0.0 and any(dose > 0 for _, _, dose in checks)      # wash-out first, then a prescription
    late = [c for age, c, _ in checks if age > 60]
    assert late and all(100.0 <= c <= 420.0 for c in late)


def test_gpv_classes():
    assert [gt.classify_gpv(x) for x in (0.0, 2.7, 2.8, 6.6, 6.7, 10.0)] == ["classic", "classic", "mild", "mild",
                                                                             "MHP", "MHP"]
    assert [gt.classify_phe(x) for x in (2000.0, 900.0, 300.0, 80.0)] == ["classic", "mild", "MHP", "normal"]
    apv = {"p.A": 0.0, "p.B": 5.0}
    assert gt.gpv("p.A", "p.B", apv) == 5.0 and gt.gpv("p.A", "p.A", apv) == 0.0
    assert gt.gpv("p.A", gt.WILD_TYPE, apv) == 10.0 and gt.gpv("p.A", "p.unknown", apv) is None


def test_residual_activity_of_a_genotype():
    activity = {"p.A": 0.02, "p.B": 0.40, "p.C": 1.30}
    assert gt.residual_activity("p.A", "p.B", activity) == pytest.approx(0.21)
    assert gt.residual_activity("p.B", "p.B", activity, gamma=2.0) == pytest.approx(0.16)
    assert gt.residual_activity("p.C", gt.WILD_TYPE, activity) == 1.0            # capped at wild type
    assert gt.residual_activity("p.A", "p.missense_unknown", activity) is None
    for null in ("p.R243*", "p.L41Qfs*15", "IVS10-11G>A", "c.1315+1G>A", "p.M1V", "p.K42del"):
        assert gt.is_null(null) and gt.residual_activity(null, null, activity) == 0.0
    assert not gt.is_null("p.R408W")
    assert all(len(pair) == 2 for pair in gt.PANEL)


def test_biopku_cell_parser():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from parse_biopku import numbers
    assert numbers("73*") == [73.0] and numbers("0\n62") == [0.0, 62.0] and numbers("<1") == [0.5]
    assert numbers("15\n25*\n101") == [15.0, 25.0, 101.0] and numbers("") == [] and numbers(None) == []
    assert numbers("10-20") == [15.0] and numbers("n.d.") == []
