"""Regression against the authors' published day models (Dataverse SGQUEH ♀ / ECAJUW ♂).

These tests need the fetched data ($PKU_WBM_DATA/raw); they are skipped when it is absent.
"""

from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from pku_wbm.build import paper_inputs as pi
from pku_wbm.paths import raw_dir

DAY_DIRS = {"female": "dataverse/SGQUEH_female_infant_WBMs", "male": "dataverse/ECAJUW_male_infant_WBMs"}


def day_model_path(sex: str, day: int) -> Path:
    return raw_dir() / DAY_DIRS[sex] / f"{sex}_day_{day}.mat"


def stored_parameters(sex: str, day: int):
    p = day_model_path(sex, day)
    if not p.exists() or not (pi.inputs_dir()).exists():
        pytest.skip(f"{p.name} or the authors' inputs not fetched")
    raw = sio.loadmat(p, squeeze_me=True, struct_as_record=False, variable_names=["model"])
    return raw["model"]


@pytest.mark.data
@pytest.mark.parametrize("sex,day", [("female", 10), ("female", 100), ("male", 10), ("male", 100)])
def test_physiology_matches_stored(sex, day):
    m = stored_parameters(sex, day)
    ip = m.IndividualParameters
    p = pi.physiology(sex, float(ip.bodyWeight), int(ip.age))
    ow = ip.OrgansWeights
    assert [str(x) for x in ow[:, 0]] == p.organ_names
    np.testing.assert_allclose(np.array(ow[:, 1], float), p.organ_weights, rtol=1e-12)
    np.testing.assert_allclose(np.array(ow[:, 2], float), p.organ_fractions, rtol=1e-12)
    assert p.stroke_volume == pytest.approx(float(ip.StrokeVolume), rel=1e-12)
    assert p.cardiac_output == pytest.approx(float(ip.CardiacOutput), rel=1e-12)
    assert p.csf_flow_rate == pytest.approx(float(ip.CSFFlowRate), rel=1e-12)
    assert p.urine_flow_rate == pytest.approx(float(ip.UrFlowRate), rel=1e-12)
    stored_flow = ip.bloodFlowData
    assert len(p.blood_flow_txt) == stored_flow.shape[0]
    assert [str(r[0]) for r in p.blood_flow_txt] == [str(x) for x in stored_flow[:, 0]]


@pytest.mark.data
@pytest.mark.parametrize("sex,day", [("female", 10), ("male", 100)])
def test_milk_matches_stored(sex, day):
    m = stored_parameters(sex, day)
    assert pi.milk_intake(day) == float(m.diet[1])


@pytest.mark.data
@pytest.mark.parametrize("sex,day", [("female", 1), ("female", 137), ("male", 2), ("male", 180)])
def test_day_model_rebuilt_exactly(sex, day):
    """create_newborn with the stored weight gives the published model: bounds, S and coupling."""
    from pku_wbm.build.day_model import create_newborn
    from pku_wbm.io.matlab import load_mat_model

    p = day_model_path(sex, day)
    if not p.exists():
        pytest.skip(f"{p.name} not fetched")
    ref = load_mat_model(p)
    base = load_mat_model(raw_dir() / "infant-WBM-paper/models" / ("babyGirl.mat" if sex == "female" else "babyBoy.mat"))
    mm = create_newborn(base, sex, float(ref.fields["IndividualParameters"].bodyWeight), day).mm
    assert ref.rxns == base.rxns
    np.testing.assert_allclose(mm.lb, ref.lb, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(mm.ub, ref.ub, rtol=1e-12, atol=1e-12)
    assert (abs(ref.S - mm.S) > 1e-12).nnz == 0
    cb = mm.to_cbmodel()
    assert (abs(ref.C - cb.C) > 0).nnz == 0
    np.testing.assert_array_equal(ref.d, cb.d)
    np.testing.assert_array_equal(ref.dsense, cb.dsense)
