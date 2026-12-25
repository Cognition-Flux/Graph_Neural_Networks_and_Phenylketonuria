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


# ---------------------------------------------------------------- S2: the sampler on bodies with known moments

def decimals(x, k=2):
    return np.array([float(f"{y:.{k}g}") for y in np.atleast_1d(np.asarray(x, dtype=float))])


def disguise(S, l, u, rng):
    """The same body behind exact decimals: units over nine orders of magnitude, 30 % of the fluxes split in two steps, half of the
    rows mixed with others, rows rescaled, everything permuted. Returns matrix, bounds, where the fluxes went, and units."""
    S = sp.csc_matrix(S)
    m, n = S.shape
    unit = decimals(10 ** rng.uniform(-3, 6, n))
    pick = np.flatnonzero(rng.random(n) < 0.3)
    q = len(pick)
    c = decimals(10 ** rng.uniform(-1, 1, q))
    l1, u1 = l / unit, u / unit
    A = (S @ sp.diags(unit)).tolil()
    W = sp.lil_matrix((m, q))
    for a, j in enumerate(pick):
        W[:, a] = A[:, [j]].toarray() * c[a]
        A[:, j] = 0
    E = sp.csc_matrix((np.ones(q), (np.arange(q), pick)), shape=(q, n))
    B = sp.csr_matrix(sp.bmat([[A.tocsc(), W.tocsc()], [E, -sp.diags(c)]]))
    M = B.shape[0]
    order = rng.permutation(M)
    src, dst = order[: M // 2], order[M // 2: 2 * (M // 2)]
    B = B + sp.csr_matrix((rng.choice([-2.0, -1.0, 1.0, 2.0, 3.0], M // 2), (dst, src)), shape=(M, M)) @ B
    B = sp.csc_matrix(sp.diags(10.0 ** rng.integers(-2, 3, M)) @ B)
    B.data = decimals(B.data, 8)
    B.eliminate_zeros()
    big = np.full(q, 1e6 * max(np.abs(u1).max(), 1))
    p = rng.permutation(n + q)
    return B[:, p], np.r_[l1, np.where(l[pick] >= 0, 0.0, -big)][p], np.r_[u1, big][p], np.argsort(p)[:n], unit


def box(n):
    w = decimals(10 ** np.linspace(-6, 3, n))
    S = rows_to_matrix([{i: 1, n + i: -1} for i in range(n)], 2 * n)
    return S, np.zeros(2 * n), np.r_[w, w], np.r_[w, w] / 2, np.r_[w, w] ** 2 / 3, n


def simplex(n, total=0.037):
    S = rows_to_matrix([{**{i: 1 for i in range(n)}, n: -1}], n + 1)
    return (S, np.r_[np.zeros(n), total], np.r_[np.full(n, 2 * total), total], np.full(n + 1, total / n),
            np.full(n + 1, 2 * total**2 / n / (n + 1)), n - 1)


def slab(n, m, c, eps):
    "Simplex with the sum of its first m fluxes inside [c, c + eps]; moments by quadrature over that sum."
    S = rows_to_matrix([{**{i: 1 for i in range(n)}, n: -1}, {**{i: 1 for i in range(m)}, n + 1: -1}], n + 2)
    s = np.linspace(c, c + eps, 20001)
    f = (m - 1) * np.log(s) + (n - m - 1) * np.log1p(-s)
    f = np.exp(f - f.max())
    f[[0, -1]] *= 0.5
    f /= f.sum()
    E = lambda g: (f * g).sum()
    first = np.r_[np.full(m, E(s) / m), np.full(n - m, E(1 - s) / (n - m)), 1, E(s)]
    second = np.r_[np.full(m, 2 * E(s * s) / (m * (m + 1))), np.full(n - m, 2 * E((1 - s) ** 2) / ((n - m) * (n - m + 1))), 1, E(s * s)]
    return S, np.r_[np.zeros(n), 1, c], np.r_[np.full(n, 2.0), 1, c + eps], first, second, n - 1


@pytest.mark.parametrize("body, room", [
    (box(1000), 1e-5), (simplex(1000), 1e-5), (slab(1000, 400, 0.3, 1e-6), 1e-9), (slab(400, 150, 0.3, 0.02), 1e-5),
], ids=["box", "simplex", "thin slab", "slab"])
def test_known_moments(body, room):
    from pku_wbm.sampling import sparse_chr as sc

    S, l, u, first, second, dimension = body
    B, lb, ub, at, unit = disguise(S, l, u, np.random.default_rng(1))
    p = pt.prepare(B, lb, ub, room=room)
    assert p.dimension == dimension and p.proof
    r = sc.sample(p, threads=THREADS)
    assert r.failed == []
    x = r.v[at] * unit[:, None]
    ok = x.std(1) > 1e-9 * np.abs(x).max(1)
    for power, expected in ((1, first), (2, second)):
        by_chain = (x[ok] ** power).reshape(ok.sum(), -1, 64).mean(1)
        z = (by_chain.mean(1) - expected[ok]) / (by_chain.std(1, ddof=1) / 8)
        assert 0.9 < np.sqrt(np.mean(z**2)) < 1.1


def test_threads_and_kernels_give_the_same_bytes(monkeypatch):
    from pku_wbm.sampling import kernel, sparse_chr as sc

    p = pt.prepare(*cobra_body("textbook.xml.gz"))
    run = lambda **kw: sc.sample(p, draws=1024, burn=100, thin=5, longer=0, **kw).v
    a = run(threads=1)
    assert np.array_equal(a, run(threads=3)) and not np.array_equal(a, run(threads=1, seed=2))
    if kernel.get_kernel().name == "c++":
        monkeypatch.setattr(sc, "get_kernel", kernel.fallback)
        assert np.array_equal(a, run(threads=2))


def test_kernel_handles_more_than_65536_groups():
    from pku_wbm.sampling import kernel

    n = 70000
    width = 1 + np.arange(n) / n
    ptr = np.arange(n + 1, dtype=np.int64)
    x = np.full((n, 8), 0.25)
    state = np.random.default_rng(0).integers(1, 2**63, 8).astype(np.uint64)
    mean = np.zeros(n)
    for _ in range(200):
        kernel.get_kernel().sweeps(x, np.zeros(10, dtype=np.int64), n, ptr, ptr[1:].copy(), np.arange(n, dtype=np.uint32), np.ones(n),
                                   np.stack([np.zeros(n), width], 1).copy(), state)
        mean += x.mean(1) / 200
    error = 2 * mean / width - 1
    assert max(np.sqrt(np.mean(e**2)) for e in (error[:65536], error[65536:])) < 0.02


def test_a_library_is_compiled_once_and_whole(tmp_path, monkeypatch):
    import shutil

    from pku_wbm.sampling import kernel

    if shutil.which("g++") is None:
        pytest.skip("no compiler")
    monkeypatch.setenv("PKU_WBM_CACHE", str(tmp_path))
    first = kernel.library()
    stamp = first.stat().st_mtime_ns
    assert kernel.library() == first and first.stat().st_mtime_ns == stamp
    assert [f.name for f in tmp_path.iterdir()] == [first.name]


@pytest.mark.data
@pytest.mark.slow
def test_liver_healthy_and_pku_are_independent():
    from pku_wbm.sampling import sparse_chr as sc

    draws = []
    for case in ("avg_healthy", "avg_pku"):
        k = liver_case(case)
        r = sc.sample(pt.prepare(k.S, k.lb, k.ub, k.ids), seed=1, threads=THREADS)
        assert r.failed == [], r.checks
        draws.append(r.v)
    ok = np.logical_and(*(v.std(1) > 1e-9 for v in draws))
    a, b = ((v[ok] - v[ok].mean(1, keepdims=True)) / v[ok].std(1, keepdims=True) for v in draws)
    c = (a * b).mean(1)
    assert np.sqrt(np.mean(c**2)) < 0.015 and np.abs(c).max() < 0.06


# ---------------------------------------------------------------- S3: loops

TRIANGLE = rows_to_matrix([{0: 1, 1: -1, 3: 1}, {1: 1, 2: -1}, {2: 1, 3: -1, 4: -1}], 5)
# v0 brings A in; A -> B -> C (v1, v2); C -> A (v3) closes the circle; v4 takes C out


def test_loops_of_a_triangle():
    from pku_wbm.sampling import loops

    lb, ub = np.zeros(5), np.array([1.0, 1000, 1000, 1000, 10])
    J, d = loops.loop_space(TRIANGLE, lb, ub, [0, 4])
    assert J.tolist() == [1, 2, 3] and d == 1
    v = np.array([[0.4, 7.4, 7.4, 7.0, 0.4], [0.0, 5.0, 5.0, 5.0, 0.0]]).T
    w, solved = loops.remove_loops(TRIANGLE, lb, ub, v, J)
    assert solved.all()
    np.testing.assert_allclose(w, np.array([[0.4, 0.4, 0.0], [0.0, 0.0, 0.0]]).T, atol=1e-12)
    ub[3] = 0                               # the way back is closed: no circle left
    assert loops.loop_space(TRIANGLE, lb, ub, [0, 4]) [1] == 0 and len(loops.loop_reactions(TRIANGLE, lb, ub, [0, 4])) == 0


def test_loop_removal_respects_forced_fluxes():
    from pku_wbm.sampling import loops

    lb, ub = np.array([0, 2.0, 0, 0, 0]), np.array([1.0, 1000, 1000, 1000, 10])   # v1 is measured: at least 2
    v = np.array([[0.4, 7.4, 7.4, 7.0, 0.4]]).T
    w, _ = loops.remove_loops(TRIANGLE, lb, ub, v, [1, 2, 3])
    np.testing.assert_allclose(w[:, 0], [2, 2, 1.6], atol=1e-12)


@pytest.mark.data
def test_loops_of_the_liver():
    from pku_wbm.sampling import loops, sparse_chr as sc

    k = liver_case("avg_pku")
    J, d = loops.loop_space(k.S, k.lb, k.ub, k.network.reactions["exchange"].to_numpy())
    assert (len(J), d) == (1851, 1259)
    v = sc.sample(pt.prepare(k.S, k.lb, k.ub, k.ids, proof=False), draws=1024, burn=200, thin=2, bases=4, threads=THREADS, longer=0).v
    a, solved = loops.remove_loops(k.S, k.lb, k.ub, v, J, threads=1)
    b, _ = loops.remove_loops(k.S, k.lb, k.ub, v, J, threads=3)
    assert solved.all() and a.tobytes() == b.tobytes()
    assert np.abs(v[J]).max() > 100 and np.abs(a).max() < 1.5
    assert not ((np.abs(a) < 1e-9) & (a != 0)).any()
    whole = v.copy()
    whole[J] = a
    assert np.abs(k.S @ whole).max() < 1e-9
    assert (whole >= k.lb[:, None]).all() and (whole <= k.ub[:, None]).all()
