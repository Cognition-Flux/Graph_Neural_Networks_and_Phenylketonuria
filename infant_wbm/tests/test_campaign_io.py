"""The file contract: what is written reads back equal, and equal input gives equal bytes in every process."""

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pku_wbm import campaign_io as io


def tiny_run(folder):
    summary = pd.DataFrame({c: [0.0] * 5 for c in io.SUMMARY_COLUMNS})
    return io.write_run(folder, np.arange(8.0).reshape(4, 2), np.array([1, 3]), np.ones((4, 1)), np.array([3]), summary,
                        dict(case="a", seed=1, instance="v0", draws=4))


def test_run_reads_back(tmp_path):
    assert tiny_run(tmp_path) == ["fluxes.safetensors", "summary.parquet"]
    full = io.read_run(tmp_path, dense=5)
    assert full["v"].shape == (4, 5) and full["v"][:, 1].tolist() == [0, 2, 4, 6] and not full["v"][:, [0, 2, 4]].any()


def test_same_run_same_bytes_in_every_process(tmp_path):
    code = ("import sys, pathlib; sys.path.insert(0, sys.argv[1]); from test_campaign_io import tiny_run; from pku_wbm import campaign_io as io; "
            "p = pathlib.Path(sys.argv[2]); print([io.sha256(p / f) for f in tiny_run(p)])")
    out = {subprocess.run([sys.executable, "-c", code, __file__.rsplit("/", 1)[0], str(tmp_path)], capture_output=True, text=True, check=True).stdout
           for _ in range(4)}
    assert len(out) == 1


def test_run_refuses_what_is_not_a_number(tmp_path):
    with pytest.raises(ValueError, match="finite"):
        io.write_run(tmp_path, np.array([[np.nan]]), np.array([0]), np.ones((1, 1)), np.array([0]), pd.DataFrame({c: [0.0] for c in io.SUMMARY_COLUMNS}))


def instance():
    S = sp.csc_matrix(np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]]))
    reactions = pd.DataFrame(dict(id=["a", "b", "c"], name="n", equation="", lb_model=0.0, ub_model=9.0, lb=0.0, ub=9.0, added=False, exchange=False))
    corrections = pd.DataFrame(columns=["id", "reason", "source", "old_lb", "old_ub", "new_lb", "new_ub"])
    net = io.Network("net", S, reactions, pd.DataFrame(dict(id=["m", "n"], kind="metabolite")), corrections)
    cases = pd.DataFrame([dict(case="x", network="net", condition="healthy", person="avg", options="{}", dimension=1, closed_by_genes=0, blocked=0)])
    return net, cases, pd.DataFrame(columns=io.INPUT_COLUMNS)


def test_instance_is_frozen_and_reads_back(tmp_path, monkeypatch):
    monkeypatch.setenv("PKU_WBM_DATA", str(tmp_path))
    net, cases, inputs = instance()
    lb, ub = np.zeros(3), np.array([1.0, 2.0, 3.0])
    io.write_instance("t", {"net": net}, {"x": (lb, ub)}, cases, inputs)
    case = io.load_case("t", "x")
    assert (case.S != net.S).nnz == 0 and case.ub.tolist() == [1, 2, 3] and case.ids == ["a", "b", "c"] and len(io.instance_sha("t")) == 64
    with pytest.raises(FileExistsError):
        io.write_instance("t", {"net": net}, {"x": (lb, ub)}, cases, inputs)
    with pytest.raises(ValueError, match="cross"):
        io.write_instance("u", {"net": net}, {"x": (ub, lb)}, cases, inputs)
