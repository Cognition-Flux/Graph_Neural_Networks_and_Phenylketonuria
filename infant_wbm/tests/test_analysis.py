"""The paired contrast between virtual people."""

import importlib.util
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("analysis", Path(__file__).resolve().parents[1] / "scripts" / "analyse_human_gem_sampling.py")
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)


def test_paired_contrast_counts_people_not_draws():
    healthy = np.array([[1.0, 2.0, 0.0], [2.0, 2.0, 0.0], [3.0, 2.0, 0.0], [4.0, 2.0, 0.0]])
    pku = healthy + np.array([[-0.5, 1.0, 0.0], [-0.5, -1.0, 0.0], [-0.6, 1.0, 0.0], [-0.4, -1.0, 0.0]])
    r = A.paired(healthy, pku)
    assert r["people_down"].tolist() == [4, 2, 0] and r["people_up"].tolist() == [0, 2, 0]
    assert np.isclose(r["effect"][0], -0.5 / np.std([-0.5, -0.5, -0.6, -0.4], ddof=1)) and np.isclose(r["effect"][1], 0) and np.isnan(r["effect"][2])


def test_coupled_share_of_variance():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(400, 1))
    noise = rng.normal(size=(400, 2))
    X = np.hstack([x, 3 * x, noise[:, :1], x + noise[:, 1:]])
    r2 = A.coupled(X, np.repeat([0, 1], 200), np.array([0]))
    assert r2[0] > .999 and r2[1] > .999 and r2[2] < .05 and .35 < r2[3] < .65
