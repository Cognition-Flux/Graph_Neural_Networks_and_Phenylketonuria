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
    state = np.random.default_rng(0).integers(1, 2**63, 9).astype(np.uint64)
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
    w, solved, moved = loops.remove_loops(TRIANGLE, lb, ub, v, J)
    assert solved.all() and moved.max() < 1e-15
    np.testing.assert_allclose(w, np.array([[0.4, 0.4, 0.0], [0.0, 0.0, 0.0]]).T, atol=1e-12)
    T = TRIANGLE.tocoo()                    # a stored zero is no coefficient
    stored = sp.csc_matrix((np.r_[T.data, 0.0], (np.r_[T.row, 0], np.r_[T.col, 2])), shape=T.shape)
    np.testing.assert_array_equal(loops.remove_loops(stored, lb, ub, v, J)[0], w)
    ub[3] = 0                               # the way back is closed: no circle left
    assert loops.loop_space(TRIANGLE, lb, ub, [0, 4]) [1] == 0 and len(loops.loop_reactions(TRIANGLE, lb, ub, [0, 4])) == 0


def test_loop_removal_respects_forced_fluxes():
    from pku_wbm.sampling import loops

    lb, ub = np.array([0, 2.0, 0, 0, 0]), np.array([1.0, 1000, 1000, 1000, 10])   # v1 is measured: at least 2
    v = np.array([[0.4, 7.4, 7.4, 7.0, 0.4]]).T
    w, *_ = loops.remove_loops(TRIANGLE, lb, ub, v, [1, 2, 3])
    np.testing.assert_allclose(w[:, 0], [2, 2, 1.6], atol=1e-12)


def test_conserved_moieties_of_the_loops():
    from pku_wbm.sampling import loops

    Q = loops.conserved(TRIANGLE[:, [1, 2, 3]]).toarray()       # A + B + C stays the same as they turn
    np.testing.assert_allclose(np.abs(Q), np.full((3, 1), 3 ** -0.5), atol=1e-15)
    S, lb, ub, ids = cobra_body("iJO1366.xml.gz")
    A = S[:, loops.loop_reactions(S, lb, ub, np.diff(S.indptr) == 1)]
    Q = loops.conserved(A)
    assert Q.shape[1] == A.shape[0] - np.linalg.matrix_rank(A.toarray())
    assert np.abs((Q.T @ A).toarray()).max() < 1e-14 and np.abs((Q.T @ Q).toarray() - np.eye(Q.shape[1])).max() < 1e-14


@pytest.mark.parametrize("most", [1000, 10])
def test_rounding_of_the_draws_does_not_stop_the_loop_removal(most, monkeypatch):
    """The draws of iJO1366 are balanced to about 1e-12, the tolerance of the programs. Before the projection many
    ended as infeasible, and so did all 10,240 of the case p10_pku of v1. A true imbalance must still be seen."""
    from pku_wbm.sampling import diagnostics as dg, loops, sparse_chr as sc

    S, lb, ub, ids = cobra_body("iJO1366.xml.gz")
    lb, ub = np.maximum(lb, -most), np.minimum(ub, most)
    v = sc.sample(pt.prepare(S, lb, ub, ids, proof=False), draws=1024, burn=500, thin=10, threads=THREADS, longer=0).v
    J = loops.loop_reactions(S, lb, ub, np.diff(S.indptr) == 1)
    w, solved, moved = loops.remove_loops(S, lb, ub, v, J, threads=THREADS)
    assert solved.all() and moved.max() < 1e-12
    whole = v.copy()
    whole[J] = w
    assert np.abs(S @ whole).max() < 1e-10

    Q, rest = loops.conserved(S[:, J]), np.setdiff1d(np.arange(S.shape[1]), J)
    effect = np.abs(Q @ (Q.T @ S[:, rest])).max(0).toarray().ravel()
    wrong = v.copy()
    wrong[rest[np.argmax(effect)], 7] += 1e-8                   # one flux of one draw, by 1e-8
    seen = loops.remove_loops(S, lb, ub, wrong, J, threads=THREADS)[2]
    assert seen[7] > dg.MOVED_MAX > np.delete(seen, 7).max()
    good = dict(loops_solved=1024, draws=1024, loops_ess_min=1e4, loops_rhat_max=1.0, loops_balance=0.0, loops_violation=0.0)
    assert dg.judge_remade({**good, "loops_moved": moved.max()}) == [] and dg.judge_remade({**good, "loops_moved": seen.max()}) == ["loops_moved"]

    monkeypatch.setattr(loops, "conserved", lambda A: sp.csr_matrix((A.shape[0], 1)))       # as before: nothing is taken away
    assert not loops.remove_loops(S, lb, ub, v, J, threads=THREADS)[1].all()


@pytest.mark.data
def test_loops_of_the_liver():
    from pku_wbm.sampling import loops, sparse_chr as sc

    k = liver_case("avg_pku")
    J, d = loops.loop_space(k.S, k.lb, k.ub, k.network.reactions["exchange"].to_numpy())
    assert (len(J), d) == (1851, 1259)
    v = sc.sample(pt.prepare(k.S, k.lb, k.ub, k.ids, proof=False), draws=1024, burn=200, thin=2, bases=4, threads=THREADS, longer=0).v
    a, solved, moved = loops.remove_loops(k.S, k.lb, k.ub, v, J, threads=1)
    b, *_ = loops.remove_loops(k.S, k.lb, k.ub, v, J, threads=3)
    assert solved.all() and moved.max() < 1e-12 and a.tobytes() == b.tobytes()
    assert np.abs(v[J]).max() > 100 and np.abs(a).max() < 1.5
    assert not ((np.abs(a) < 1e-9) & (a != 0)).any()
    whole = v.copy()
    whole[J] = a
    assert np.abs(k.S @ whole).max() < 1e-9
    assert (whole >= k.lb[:, None]).all() and (whole <= k.ub[:, None]).all()


# ---------------------------------------------------------------- S4: the checks see seeded errors, and one run end to end

def slab_problem():
    S, l, u, *_ = slab(400, 150, 0.3, 0.02)
    return pt.prepare(S, l, u)


def test_ess_and_rhat():
    from pku_wbm.sampling import diagnostics as dg

    rng = np.random.default_rng(3)
    x = rng.normal(size=(160, 64, 6))
    for t in range(1, 160):
        x[t, :, 1] = 0.8 * x[t - 1, :, 1] + 0.6 * x[t, :, 1]        # effective draws: (1 - 0.8) / (1 + 0.8) of the draws
    x[:, :32, 2] += 0.5                                             # half of the chains somewhere else
    x[:, :32, 3] *= 2                                               # half of the chains wider: only the folded R-hat sees it
    x[:, :, 4] = 7.0
    x[5, 5, 5] = np.nan
    ess, rhat = dg.ess_rhat(x)
    assert 9000 < ess[0] < 11500 and rhat[0] < 1.005
    assert 850 < ess[1] < 1250                                      # 1138 in theory; the monotone sequence is a little cautious
    assert rhat[2] > 1.01 and rhat[3] > 1.01
    assert (ess[4:] == 0).all() and np.isinf(rhat[4:]).all()


def test_a_wall_moved_by_a_thousandth_is_seen():
    from pku_wbm.sampling import diagnostics as dg, sparse_chr as sc

    p = slab_problem()
    r = sc.sample(p, threads=THREADS)
    b = r.basis
    width = sc._typical_slack(b, r.x)
    assert r.failed == [] and dg.wall_error(b, p.inner.lb, p.inner.ub, width) < 1e-9
    q = int(np.argmin(width))
    for walls in (b.lower, b.upper):
        right = walls[q]
        unit = max(width[q], abs(right - b.group_centre[q]))
        walls[q] = right + 1e-3 * unit
        error = dg.wall_error(b, p.inner.lb, p.inner.ub, width)
        assert error == pytest.approx(1e-3, rel=1e-6)
        assert dg.judge({**r.checks, "wall_error": error}) == ["walls"]
        walls[q] = np.inf
        assert dg.wall_error(b, p.inner.lb, p.inner.ub, width) == np.inf
        walls[q] = right


def test_the_last_digit_of_a_far_wall_is_no_error():
    "A flux of 1e-9 below a wall at 143: one unit in the last digit of the wall was 7.7e-6 slacks (HepG2)."
    from types import SimpleNamespace
    from pku_wbm.sampling import diagnostics as dg

    top, width = 1000 / 7, np.array([4e-9])
    b = SimpleNamespace(group_of=np.zeros(1, int), group_scale=np.ones(1), group_shift=np.zeros(1), groups=1, group_centre=np.array([5e-9]),
                        lower=np.zeros(1), upper=np.array([np.nextafter(top, 200)]))
    assert dg.wall_error(b, np.zeros(1), np.array([top]), width) < 1e-15
    b.lower[0] = 4e-12                      # the near wall is still measured in slacks
    assert dg.wall_error(b, np.zeros(1), np.array([top]), width) == pytest.approx(4e-12 / 5e-9)


@pytest.mark.parametrize("sabotage, seen", [("still", {"stopped", "rhat", "ess"}), ("nan", {"finite", "rhat"}), ("outside", {"bounds"}),
                                            ("half steps", {"chord"})])
def test_a_broken_kernel_is_seen(sabotage, seen, monkeypatch):
    from pku_wbm.sampling import kernel, sparse_chr as sc

    good = kernel.get_kernel()
    main_run = []

    def sweeps(x, seq, d, ptr, mid, idx, val, lu, state):
        if len(seq) < 100 and not main_run:         # the pilots stay sound; the burn-in of the main run is the first long walk
            return good.sweeps(x, seq, d, ptr, mid, idx, val, lu, state)
        main_run.append(1)
        if sabotage == "still":
            return None
        if sabotage == "outside":                   # walls a little too far
            lu = lu + 1e-3 * (lu[:, 1] - lu[:, 0])[:, None] * np.array([-1.0, 1.0])
        if sabotage == "half steps":                # chains that keep away from the walls
            c = lu.mean(1, keepdims=True)
            lu = c + 0.97 * (lu - c)
        good.sweeps(x, seq, d, ptr, mid, idx, val, lu, state)
        if sabotage == "nan":
            x[0, 0] = np.nan

    monkeypatch.setattr(sc, "get_kernel", lambda: kernel.Kernel("broken", sweeps, None))
    r = sc.sample(slab_problem(), threads=1, longer=0)
    assert seen <= set(r.failed), r.failed


def test_summary_columns():
    from pku_wbm import campaign_io as cio
    from pku_wbm.sampling import diagnostics as dg

    v = np.vstack([np.random.default_rng(0).normal(size=1000), np.zeros(1000), np.full(1000, 2.0)])
    t = dg.summary(["a", "b", "c"], v, np.array([900.0, 1, np.nan]), np.array([1.0, 1, np.nan]), [False, True, False])
    assert set(cio.SUMMARY_COLUMNS) == set(t.columns)
    np.testing.assert_allclose(t.loc[0, ["q05", "q25", "q50", "q75", "q95"]].astype(float), np.quantile(v[0], [0.05, 0.25, 0.5, 0.75, 0.95]))
    assert t["moves"].tolist() == [True, False, True] and np.isnan(t["ess"][1]) and t["q50"][2] == 2.0


CONTROL = {     # medians of the average person, seed 1, without loops, mmol/gDW/h: section 14 of the plan
    "MAR09048": (0.301, 0.301), "MAR09034": (0.108, 0.108), "MAR06916": (1.20, 1.21), "MAR08539": (4.47e-4, 6.87e-5),
    "MAR06725": (1.13e-4, 1.21e-3), "MAR09043": (1.26e-3, 1.98e-3), "MAR09064": (2.11e-3, 1.36e-3), "MAR06772": (2.10e-3, 9.95e-4),
    "MAR11438": (4.4e-5, 7.8e-4), "MAR10440": (4.7e-5, 4.1e-4)}


@pytest.mark.data
@pytest.mark.slow
@pytest.mark.parametrize("case", ["avg_healthy", "avg_pku"])
def test_run_unit_on_the_liver(case, tmp_path):
    from pku_wbm import campaign_io as cio
    from pku_wbm.sampling.run import run_unit

    k = liver_case(case)
    out = run_unit(dict(instance="proto", case=case, seed=1, draws=10240), tmp_path, threads=THREADS)
    assert sorted(out["files"]) == ["fluxes.safetensors", "summary.parquet"] == sorted(f.name for f in tmp_path.iterdir())
    c = out["checks"]
    assert c["failed"] == [] and c["dimension"] == 2758 and c["loop_reactions"] == 1851 and c["proof_interior"] and c["proof_dual"]
    run = cio.read_run(tmp_path)
    assert run["v"].shape[0] == 10240 and run["v_uniform"].shape == (10240, 1851) and np.abs(run["v"]).max() < 1.5
    dense = cio.read_run(tmp_path, dense=len(k.ids))["v"]
    assert np.abs(k.S @ dense[:500].T.astype(float)).max() < 1e-6
    import pandas as pd

    table = pd.read_parquet(tmp_path / "summary.parquet").set_index("id")
    for r, wanted in CONTROL.items():
        assert abs(table.loc[r, "q50"]) == pytest.approx(wanted[case == "avg_pku"], rel=0.06), r


@pytest.mark.data
def test_a_refused_case_is_a_failed_check(tmp_path, monkeypatch):
    from dataclasses import replace

    from pku_wbm import campaign_io as cio
    from pku_wbm.campaign import CheckFailed
    from pku_wbm.sampling.run import run_unit

    k = liver_case("avg_healthy")
    ub = k.ub.copy()
    ub[k.network.index["MAR09048"]] = -10.0                         # an O2 uptake that nothing can burn
    lb = np.minimum(k.lb, ub)
    monkeypatch.setattr(cio, "load_case", lambda *_: replace(k, lb=lb, ub=ub))
    with pytest.raises(CheckFailed) as e:
        run_unit(dict(instance="proto", case="x", seed=1, draws=10240), tmp_path)
    assert e.value.failed == ["refused"] and e.value.checks["reason"] and not list(tmp_path.iterdir())


# ---------------------------------------------------------------- S5: another algorithm

def test_billiard_agrees_and_sees_draws_that_are_not_uniform():
    from pku_wbm.sampling import billiard, sparse_chr as sc

    p = slab_problem()
    r = sc.sample(p, threads=THREADS)
    q = billiard.contrast(p, r, threads=THREADS)
    assert q["rejected"] == 0 and max(q["rms_z"]) < 1.12 and q["max_z"] < 6 and abs(q["correlation"]) < 0.1     # few groups: wider than 1.06
    r.v = r.v.mean(1, keepdims=True) + 0.9 * (r.v - r.v.mean(1, keepdims=True))     # the same draws, a little too close to the middle
    assert max(billiard.contrast(p, r, threads=THREADS)["rms_z"]) > 1.3


@pytest.mark.data
@pytest.mark.slow
def test_billiard_agrees_on_the_liver():
    from pku_wbm.sampling import billiard, sparse_chr as sc

    k = liver_case("avg_pku")
    p = pt.prepare(k.S, k.lb, k.ub, k.ids, proof=False)
    q = billiard.contrast(p, sc.sample(p, threads=THREADS), threads=THREADS)
    assert q["rejected"] == 0 and q["start_outside"] < 0 and abs(q["correlation"]) < 0.1
    assert max(q["rms_z"]) < 1.06 and q["max_z"] < 6


# ---------------------------------------------------------------- S7: a cap on the total flux

def diamond(n, limit, rng):
    """n fluxes, half of them reversible, each leaving through an exchange that does not count: sum w |x| <= limit is the only wall in
    reach. Then w |x| follows the flat Dirichlet law: means limit / (n + 1), mean squares 2 limit^2 / (n + 1) / (n + 2)."""
    S = rows_to_matrix([{i: 1, n + i: -1} for i in range(n)], 2 * n)
    top = np.full(2 * n, 100 * limit)
    return S, np.where(np.arange(2 * n) % n < n // 2, 0.0, -top), top, np.r_[decimals(10 ** rng.uniform(-1, 1, n)), np.zeros(n)]


def test_known_moments_under_a_cap():
    from pku_wbm.sampling import budget

    n, limit = 400, 7.0
    S, l, u, w = diamond(n, limit, np.random.default_rng(4))
    B, lb, ub, at, unit = disguise(S, l, u, np.random.default_rng(5))
    weight = np.zeros(B.shape[1])
    weight[at] = w * unit
    p = pt.prepare(B, lb, ub)
    r = budget.sample_capped(p, weight, limit, threads=THREADS)
    assert p.dimension == n and r.failed == [] and r.checks["total_least"] < 1e-6 and r.checks["total_max"] <= limit * (1 + 1e-9)
    x = (r.v[at] * unit[:, None] * w[:, None])[:n]
    for values, expected in ((np.abs(x), limit / (n + 1)), (x**2, 2 * limit**2 / (n + 1) / (n + 2)), (x[n // 2:], 0.0)):
        by_chain = values.reshape(len(values), -1, 64).mean(1)
        z = (by_chain.mean(1) - expected) / (by_chain.std(1, ddof=1) / 8)
        assert 0.85 < np.sqrt(np.mean(z**2)) < 1.15


def test_the_two_capped_kernels_agree(monkeypatch):
    from pku_wbm.sampling import budget, kernel, sparse_chr as sc

    S, lb, ub, ids = cobra_body("textbook.xml.gz")
    p = pt.prepare(S, lb, ub, ids)
    weight = (np.diff(S.indptr) > 1).astype(float)
    run = lambda threads: budget.sample_capped(p, weight, 400.0, draws=1024, burn=100, thin=5, longer=0, threads=threads)
    a = run(1)
    assert np.array_equal(a.v, run(3).v) and a.checks["total_least"] < a.checks["total_max"] <= 400 * (1 + 1e-9)
    if kernel.get_kernel().name == "c++":
        monkeypatch.setattr(sc, "get_kernel", kernel.fallback)
        np.testing.assert_allclose(run(1).v[:, :64], a.v[:, :64], rtol=1e-6, atol=1e-6)


def test_a_cap_below_the_least_total_is_refused():
    from pku_wbm.sampling import budget

    p = pt.prepare(rows_to_matrix(ONE, 3), [0, 0, 1], [5, 5, 5])        # at least 1 through v0 + v1, and 1 through v2
    with pytest.raises(pt.Refused, match="least total"):
        budget.sample_capped(p, np.ones(3), 1.9)


@pytest.mark.data
@pytest.mark.slow
def test_run_unit_under_a_cap(tmp_path):
    from pku_wbm import campaign_io as cio
    from pku_wbm.sampling.run import run_unit

    liver_case("avg_healthy")
    out = run_unit(dict(instance="proto", case="avg_healthy", seed=1, draws=10240, total_flux_cap=250.0), tmp_path, threads=THREADS)
    c = out["checks"]
    assert c["failed"] == [] and c["dimension"] == 2758 and c["total_least"] < c["total_mean"] < c["total_max"] <= 250 * (1 + 1e-9)
    run = cio.read_run(tmp_path)
    assert run["v"].shape[0] == 10240 and run["v_uniform"].shape == (10240, 0) and np.abs(run["v"]).max() < 125


def test_sums_over_many_fluxes_mix_as_fast_as_single_ones():
    "With a fixed order of the directions the slack travels along the list: R-hat was 1.06 here for the long waves, 1.004 for each flux."
    from pku_wbm.sampling import sparse_chr as sc

    S, l, u, *_ = simplex(1000)
    c = sc.sample(pt.prepare(S, l, u), threads=THREADS, longer=0).checks
    assert c["collective_rhat_max"] < 1.005 and c["collective_ess_min"] > 8000


# ---------------------------------------------------------------- S6: somebody else's sampler

@pytest.mark.parametrize("name, points, steps, most", [("textbook.xml.gz", 2000, 500, 1.5), ("iJO1366.xml.gz", 360, 12000, 1.2)])
def test_hopsy_leaves_the_draws_as_they_are(name, points, steps, most):
    """hopsy (another code, another kernel, walls straight from the bounds) goes on from our draws, one chain each. If they are uniform,
    the mean change of any function of a flux is zero. No start to forget and no effective number of draws to guess: comparing with
    one long chain of hopsy needed both, and gave rms of 1.1 to 1.3 with nothing wrong. Our draws also give round coordinates, which
    change the speed of hopsy and not its law."""
    hopsy = pytest.importorskip("hopsy")
    from pku_wbm.sampling import sparse_chr as sc

    S, lb, ub, ids = cobra_body(name)
    p = pt.prepare(S, lb, ub, ids)
    r = sc.sample(p, threads=THREADS)
    assert r.failed == []
    b, inner = r.basis, p.inner
    moving, free = inner.kept[b.moves], inner.kept[b.free]
    N, t0 = b.N.toarray()[b.moves], b.t0[b.moves]
    shift, spread = r.v[free].mean(1), r.v[free].std(1)
    T = spread[:, None] * np.linalg.cholesky(np.corrcoef(r.v[free]))
    A, rhs = np.vstack([N, -N]) @ T, np.r_[ub[moving] - t0 - N @ shift, t0 + N @ shift - lb[moving]]
    size = np.linalg.norm(A, axis=1)
    problem = hopsy.Problem(A / size[:, None], rhs / size)
    pick = np.random.default_rng(3).choice(r.v.shape[1], points, replace=False)
    start = np.linalg.solve(T, r.v[free][:, pick] - shift[:, None]).T
    width = r.x.std((0, 1))

    def change(y0):
        "Standardised mean change of every group of fluxes: value, square, sign."
        def go(i):
            chain = hopsy.MarkovChain(problem, proposal=hopsy.UniformCoordinateHitAndRunProposal, starting_point=y0[i])
            return hopsy.sample(chain, hopsy.RandomNumberGenerator(i + 1), 1, thinning=steps)[1][0, -1]
        y1 = np.array([go(i) for i in range(points)])
        one, two = ((b.group_t0 + (shift + y @ T.T) @ b.group_N.toarray().T - r.x.mean((0, 1))) / width for y in (y0, y1))
        scores = []
        for f in (lambda x: x, np.square, lambda x: x > 0):
            e = f(two).astype(float) - f(one)
            moved = e.std(0) > 0
            scores.append(e[:, moved].mean(0) / (e[:, moved].std(0, ddof=1) / np.sqrt(points)))
        return scores

    scores = change(start)
    assert max(np.sqrt(np.mean(z**2)) for z in scores) < most and max(np.abs(z).max() for z in scores) < 6
    if p.dimension < 100:                               # the same draws, a little too close to the middle, are seen
        assert np.sqrt(np.mean(change(0.9 * start)[1] ** 2)) > 2 * most


# ---------------------------------------------------------------- S6: a fixed order, and the same bytes

def test_only_checks_of_many_fluxes_see_a_fixed_order(monkeypatch):
    """With the state of the shuffle at zero every sweep goes along the same list (turned by one place). R-hat and effective draws of
    every single flux pass; the sums do not."""
    from pku_wbm.sampling import kernel, sparse_chr as sc

    good = kernel.get_kernel()

    def in_order(x, seq, d, ptr, mid, idx, val, lu, state):
        state[8] = 0
        good.sweeps(x, seq, d, ptr, mid, idx, val, lu, state)

    S, l, u, *_ = simplex(1000)
    p = pt.prepare(S, l, u, proof=False)
    assert sc.sample(p, threads=THREADS, longer=0).failed == []
    monkeypatch.setattr(sc, "get_kernel", lambda: kernel.Kernel("fixed order", in_order, None))
    failed = set(sc.sample(p, threads=THREADS, longer=0).failed)
    assert "collective" in failed and not failed & {"ess", "rhat", "stopped", "starts"}


def same_bytes(params, folder):
    "run_unit with one and with three threads gives files of the same SHA-256, and another seed gives others."
    import hashlib

    from pku_wbm.sampling.run import run_unit

    sums = []
    for name, seed, threads in (("one", 1, 1), ("three", 1, 3), ("other seed", 2, 3)):
        (out := folder / name).mkdir()
        files = run_unit(dict(params, seed=seed), out, threads=threads)["files"]
        sums.append([hashlib.sha256((out / f).read_bytes()).hexdigest() for f in files])
    return sums[0] == sums[1] and sums[0][0] != sums[2][0]


@pytest.mark.parametrize("cap", [{}, {"total_flux_cap": 400.0}])
def test_run_unit_writes_the_same_bytes_with_one_and_three_threads(cap, tmp_path, monkeypatch):
    import pandas as pd

    from pku_wbm import campaign_io as cio

    S, lb, ub, ids = cobra_body("textbook.xml.gz")
    reactions = pd.DataFrame({"id": ids, "exchange": np.diff(S.indptr) == 1, "lb": lb, "ub": ub})
    net = cio.Network("core", S, reactions, pd.DataFrame({"kind": ["metabolite"] * S.shape[0]}), pd.DataFrame())
    monkeypatch.setattr(cio, "load_case", lambda *_: cio.Case("x", net, lb, ub))
    assert same_bytes(dict(instance="none", case="x", draws=4096, **cap), tmp_path)


@pytest.mark.data
@pytest.mark.slow
def test_the_liver_gives_the_same_bytes_with_one_and_three_threads(tmp_path):
    liver_case("avg_pku")
    assert same_bytes(dict(instance="proto", case="avg_pku", draws=4096), tmp_path)
