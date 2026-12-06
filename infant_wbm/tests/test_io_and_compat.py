import numpy as np
import pytest
import scipy.io as sio
import scipy.sparse as sp

from pku_wbm.io.matlab import load_mat_model
from pku_wbm.matlab_compat import fix, mround, num2str, strmatch


def test_mround_half_away_from_zero():
    assert mround(0.5) == 1.0 and mround(-0.5) == -1.0 and mround(2.5) == 3.0  # Python round gives 0, -0, 2
    assert mround(2.675, 2) == 2.68 and mround(1.00755, 4) == 1.0076  # scaled value is exactly ...5
    assert mround(0.49999999999999994) == 0.0  # floor(x + 0.5) would give 1
    assert mround(1.23456, 4) == 1.2346
    np.testing.assert_array_equal(mround(np.array([0.5, 1.5, -2.5])), [1.0, 2.0, -3.0])


def test_fix_and_strmatch():
    assert fix(-2.7) == -2.0 and fix(2.7) == 2.0
    items = ["Liver_PHETHPTOX2", "Liver_PHETHPTOX2m", "Kidney_PHETHPTOX2"]
    assert list(strmatch("Liver_PHETHPTOX2", items)) == [0, 1]
    assert list(strmatch("Liver_PHETHPTOX2", items, exact=True)) == [0]


def test_num2str():
    assert num2str(3.0) == "3"
    assert num2str(0.75) == "0.75"


def test_load_v5_cobra_struct(tmp_path):
    S = sp.csc_matrix(np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]]))
    model = {
        "rxns": np.array(["EX_a", "R1", "R1"], dtype=object),  # duplicate id on purpose
        "mets": np.array(["a[c]", "b[c]"], dtype=object),
        "S": S, "lb": np.array([-10.0, 0, 0]), "ub": np.array([0.0, 1000, 1000]), "c": np.array([0.0, 0, 1]),
        "b": np.zeros(2), "csense": "EE", "osenseStr": "max",
        "C": sp.csc_matrix(np.array([[0.0, 1.0, -20000.0]])), "d": np.zeros(1), "dsense": "L",
        "ctrs": np.array(["slack_R1"], dtype=object), "metHMDBID": np.array(["HMDB1", ""], dtype=object),
    }
    path = tmp_path / "m.mat"
    sio.savemat(path, {"model": model})
    m = load_mat_model(path)
    assert m.rxns == ["EX_a", "R1", "R1__dup1"] and m.repairs == [("rxn", "R1", "R1__dup1")]
    assert m.S.shape == (2, 3) and m.osense == -1
    assert m.C.shape == (1, 3) and list(m.dsense) == ["L"] and m.ctrs == ["slack_R1"]
    assert m.str_field("metHMDBID") == ["HMDB1", ""]
    np.testing.assert_array_equal(m.lb, [-10, 0, 0])


def test_load_rejects_non_model(tmp_path):
    path = tmp_path / "x.mat"
    sio.savemat(path, {"x": np.arange(3)})
    with pytest.raises(ValueError):
        load_mat_model(path)
