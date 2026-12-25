"""Preparation, sampler, loop removal and checks of pku_wbm.sampling, on bodies with known answers and on real networks."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

from pku_wbm.paths import PROJECT_ROOT, raw_dir
from pku_wbm.sampling import polytope as pt

THREADS = min(3, int(os.environ.get("NUMBA_NUM_THREADS", "3")))
INF = np.inf


# ---------------------------------------------------------------- networks

def rows_to_matrix(rows, n):
    r, c, v = zip(*((i, j, x) for i, row in enumerate(rows) for j, x in row.items()))
    return sp.csc_matrix((v, (r, c)), shape=(len(rows), n), dtype=float)


def cobra_body(name):
    "Matrix, bounds and names of a model that comes with cobrapy."
    cobra = pytest.importorskip("cobra")
    from cobra.io import read_sbml_model

    m = read_sbml_model(str(Path(cobra.__file__).parent / "data" / name))
    S = sp.csc_matrix(cobra.util.array.create_stoichiometric_matrix(m))
    return S, *(np.array([getattr(r, b) for r in m.reactions], dtype=float) for b in ("lower_bound", "upper_bound")), [r.id for r in m.reactions]


def mat_body(path):
    from pku_wbm.io.matlab import load_mat_model

    if not Path(path).exists():
        pytest.skip(f"no {Path(path).name}")
    m = load_mat_model(path)
    return sp.csc_matrix(m.S), np.asarray(m.lb, dtype=float).copy(), np.asarray(m.ub, dtype=float).copy(), list(m.rxns)


def largest(S, lb, ub, j):
    A, r, c = pt.equilibrate(S)
    cost = np.zeros(len(lb))
    cost[j] = -1
    zero = np.zeros(len(r))
    return float(pt.solve_lp_surely(A, cost, lb / c, ub / c, zero, zero).x[j] * c[j])


def liver_case(name):
    from pku_wbm import campaign_io as cio

    if not (cio.instance_dir("proto") / "INSTANCE.json").exists():
        pytest.skip("no instance proto")
    return cio.load_case("proto", name)


# ---------------------------------------------------------------- S1: preparation

ONE = [{0: 1, 1: 1, 2: -1}]                 # v0 + v1 = v2
PAIR = [{0: 1, 1: -1}]                      # v0 = v1
CHAIN = [{0: 1, 1: 1, 2: -1}, {1: 1, 3: -1}]
APART = [{0: 1, 1: -1}, {2: 1, 3: -1}]


@pytest.mark.parametrize("rows, lb, ub, dimension", [
    (ONE, [0, 0, 1], [1, 1, 1], 1),         # a flux fixed at 1
    (ONE, [0, 0, 1], [1, 1, 5], 2),         # a lower bound on the sum
    (ONE, [0, 0, 0], [INF, 1e30, 5], 2),    # infinite caps, bounded body
    (ONE, [-1, -1, -2], [1, 1, 2], 2),      # no zero bound
])
def test_dimension_of_small_bodies(rows, lb, ub, dimension):
    p = pt.prepare(rows_to_matrix(rows, len(lb)), lb, ub)
    assert p.dimension == dimension and p.proof
    v = p.basis.t0 + p.basis.N @ p.basis.centre[p.basis.free]
    np.testing.assert_allclose(v, p.basis.centre, atol=1e-15)


@pytest.mark.parametrize("rows, lb, ub, says", [
    (PAIR, [0, 1], [1, 5], "force one another"),
    (PAIR, [0, 2], [1, 5], "contradict one another"),
    (PAIR, [5, 0], [1, 9], "above upper"),
    (PAIR, [0, 0], [INF, INF], "unbounded"),
    (PAIR, [0, 0], [1, np.nan], "not a number"),
    (PAIR, [0, 0], [1e-14, 1], "dust"),
])
def test_ill_posed_bodies_are_refused_with_names(rows, lb, ub, says):
    with pytest.raises(pt.Refused, match=says) as e:
        pt.prepare(rows_to_matrix(rows, len(lb)), lb, ub, ["PAH", "QDPR"])
    assert "PAH" in str(e.value) or "QDPR" in str(e.value)


@pytest.mark.parametrize("rows, lb, ub, point", [
    (PAIR, [0, 1], [1, 5], [1, 1]),
    (CHAIN, [0, 0, 2, 0], [1, 5, 5, 1], [1, 1, 2, 1]),      # three bounds force one another
    (ONE, [1, 0, 0], [5, 5, 1], [1, 0, 1]),
])
def test_tighten_finds_the_single_point(rows, lb, ub, point):
    with pytest.raises(pt.SinglePoint) as e:
        pt.prepare(rows_to_matrix(rows, len(lb)), lb, ub, tighten=True)
    np.testing.assert_allclose(e.value.point, point, atol=1e-9)


def test_tighten_keeps_what_is_free():
    p = pt.prepare(rows_to_matrix(APART, 4), [0, 1, 0, 0], [1, 5, 10, 10], tighten=True)
    assert p.dimension == 1 and p.proof and len(p.inner.forced) + len(p.inner.released) == 2


def test_stored_zero_is_harmless():
    S = sp.coo_matrix((np.array([1.0, 1.0, -1.0, 0.0]), ([0] * 4, [0, 1, 2, 3])), shape=(1, 4))
    assert pt.prepare(S, np.zeros(4), np.array([1, 1, 1.5, 4])).dimension == 3


def test_proportional_fluxes_form_one_group():
    # v1 = 2 v0, v2 = v1 / 4; the caps of v1 and v2 also bind v0
    p = pt.prepare(rows_to_matrix([{0: 2, 1: -1}, {1: 1, 2: -4}], 3), [0, 0.2, 0], [10, 8, 1.5])
    b = p.basis
    assert (p.dimension, b.groups) == (1, 1)
    lead = p.inner.kept[b.representative[0]]
    one = b.group_scale[lead] / b.group_scale[0]
    assert np.isclose(b.lower[0] / one, 0.1) and np.isclose(b.upper[0] / one, 3.0)


def test_fingerprint_depends_on_bounds():
    S = rows_to_matrix(ONE, 3)
    a, b = (pt.prepare(S, [0, 0, 0], [1, 1, top]).fingerprint for top in (5, 5.0001))
    assert a != b and a == pt.prepare(S, [0, 0, 0], [1, 1, 5]).fingerprint


@pytest.mark.parametrize("name, dimension", [("textbook.xml.gz", 24), ("iJO1366.xml.gz", 582)])
def test_dimension_of_e_coli(name, dimension):
    p = pt.prepare(*cobra_body(name))
    assert p.dimension == dimension and p.proof


@pytest.mark.data
@pytest.mark.parametrize("case", ["avg_healthy", "avg_pku"])
def test_dimension_of_the_liver(case):
    k = liver_case(case)
    p = pt.prepare(k.S, k.lb, k.ub, k.ids)
    assert p.dimension == k.info["dimension"] == 2758 and p.proof


@pytest.mark.data
def test_dimension_of_human_gem():
    p = pt.prepare(*mat_body(raw_dir() / "Human-GEM" / "model" / "Human-GEM.mat"))
    assert p.dimension == 4624 and p.proof


@pytest.mark.data
def test_human_gem_with_growth():
    S, lb, ub, ids = mat_body(raw_dir() / "Human-GEM-2.2.0" / "model" / "Human-GEM.mat")
    j = ids.index("MAR13082")
    top = largest(S, lb, ub, j)
    lb[j] = float(f"{0.9 * top:.6g}")
    assert pt.prepare(S, lb, ub, ids, proof=False).dimension == 4563
    lb[j] = 1.001 * top
    with pytest.raises(pt.Refused, match="MAR13082"):
        pt.prepare(S, lb, ub, ids)


@pytest.mark.data
def test_dimension_of_the_reduced_recon3d():
    S, lb, ub, ids = mat_body(PROJECT_ROOT.parent / "COBRA_models" / "GEM_Recon3_thermocurated_redHUMAN_AA.mat")
    at = {r: i for i, r in enumerate(ids)}
    mets = mat_mets(PROJECT_ROOT.parent / "COBRA_models" / "GEM_Recon3_thermocurated_redHUMAN_AA.mat")
    for r in ("biomass_maintenance", "PHETHPTOX2"):
        lb[at[r]] = ub[at[r]] = 0
    R = S.tocsr()
    for x in ("tyr_L_e", "dhbpt_e", "thbpt_e"):
        lb[R[mets.index(x)].indices] = ub[R[mets.index(x)].indices] = 0
    lb[at["biomass"]], ub[at["biomass"]] = 0.5 * 31.10405056075393, 100
    lb[at["r0399"]], ub[at["r0399"]] = 0, 5
    for r in ("DHPR2", "THBPT4ACAMDASE", "r0403", "DHPR", "r0398", "HMR_6728"):
        lb[at[r]], ub[at[r]] = 0, 33.5
    p = pt.prepare(S, lb, ub, ids)
    assert p.dimension == 4207 and p.proof


def mat_mets(path):
    from pku_wbm.io.matlab import load_mat_model

    return list(load_mat_model(path).mets)
