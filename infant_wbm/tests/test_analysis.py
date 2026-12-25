"""The paired contrast between virtual people."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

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


def test_changed_needs_size_and_certainty(monkeypatch):
    """A change counts when it is 10 % or more and beyond the noise of the sampling; a turn of direction counts as growth."""
    table = lambda mean, sd: pd.DataFrame(dict(mean=mean, sd=sd, ess=10000.0), index=[f"R{i}" for i in range(len(mean))])
    runs = dict(a=table([1.0, 1.0, 1.0, -1.0, 1.0, 1e-8, 0.0], [.1, .1, 90.0, .1, .1, .1, 0.0]), b=table([1.2, 1.05, 1.2, -0.8, -1.0, 2e-8, 0.5], [.1, .1, 90.0, .1, .1, .1, .1]))
    monkeypatch.setattr(A, "summary", lambda version, run: runs[run])
    #                                    grows, too small, only noise, shrinks, turns, tiny, starts
    assert A.changed("v", "a", "b").tolist() == [1, 0, 0, -1, 1, 0, 1]
    assert (A.changed("v", "a", "a") == 0).all()
