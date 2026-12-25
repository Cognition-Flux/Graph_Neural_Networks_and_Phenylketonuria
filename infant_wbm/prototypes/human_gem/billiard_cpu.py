"""Uniform samples of {v : S v = b, lb <= v <= ub} by a billiard walk, starting from a strictly interior point (numpy, scipy, numba).

Order of the calls: eliminate, centre, prepare, pack (optional), sample, fluxes.

x : fluxes left after the exact elimination, v = offset + slope * x[member]; x0 : centre; D : diagonal Hessian of the barrier at x0; scale = D^-1/2
e = (x - x0) / scale : metric coordinates; A = R diag(scale), independent rows only; the polytope lies in A e = 0
p : one number for each class of fully coupled fluxes: p = e[rep] * inv, and back e[row] = val * p[lab]
C : float32 matrix of the classes, unit diagonal, column-major; L < 0 < U : walls of the classes; the centre is p = 0
"""
import os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import numpy as np, numba as nb, scipy.sparse as sp
from numba.extending import intrinsic
from scipy.linalg.lapack import dpstrf
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

BLOCK = 64                        # classes per block; the number of classes is padded to a multiple of it
BIG = 16                          # entries of each column that the 16-bit matrix keeps as float32
FAST = dict(fastmath=True, error_model="numpy", nogil=True)


# ---------------------------------------------------------------- the hot loop

@intrinsic
def fast_max(typingctx, a, b):    # Numba's own min/max stay scalar in a reduction, even with fastmath=True; this one is vectorised
    def codegen(context, builder, signature, args):
        larger = builder.fcmp_ordered(">", args[0], args[1], flags=("fast",))
        return builder.select(larger, args[0], args[1], flags=("fast",))
    return a(a, a), codegen


@nb.njit(**FAST)
def walk(p, w, T, C, L, U, max_reflections):
    """Move one chain along a path of length T; p and w (float64) change in place. Returns the reflections, or -1."""
    n = p.shape[0]
    left = T; t = 0.0; c = 0.0; wall = 0.0; i = 0; last = -1; hits = 0
    while True:
        left -= t
        best = left; hit = -1; g = C[:, i]
        for b in range(0, n, BLOCK):
            pb = p[b:b + BLOCK]; wb = w[b:b + BLOCK]; gb = g[b:b + BLOCK]; Lb = L[b:b + BLOCK]; Ub = U[b:b + BLOCK]
            over = -1e30
            for j in range(BLOCK):
                x = pb[j] + t * wb[j]          # finish the last move
                y = wb[j] - c * gb[j]          # reflect
                pb[j] = x; wb[j] = y
                h = x + best * y               # position at the earliest hit known so far
                over = fast_max(over, fast_max(h - Ub[j], Lb[j] - h))
            if over > 0.0:                     # a class of this block hits earlier: only now divide
                for j in range(BLOCK):
                    y = wb[j]
                    if y > 0.0: z = (Ub[j] - pb[j]) / y
                    elif y < 0.0: z = (Lb[j] - pb[j]) / y
                    else: continue
                    if z < best: best = z; hit = b + j
        if last >= 0: p[last] = wall           # the reflected class stands exactly on its wall
        if hit < 0:
            for j in range(n): p[j] += left * w[j]
            return hits
        if hits >= max_reflections: return -1
        t = best if best > 0.0 else 0.0
        i = hit; last = hit; c = 2.0 * w[hit]; wall = U[hit] if w[hit] > 0.0 else L[hit]; hits += 1


@nb.njit(**FAST)
def path16(p, w, T, M, L, U, max_reflections):
    """walk() with the matrix in 16 bits and p, w, L, U in float32; only the remaining length stays in float64."""
    f = np.float32; small, factor, big, where = M; n = p.shape[0]; zero = f(0)
    left = T; t = f(0); c = f(0); wall = f(0); i = 0; last = -1; hits = 0
    while True:
        left -= t
        best = f(left); hit = -1; g = small[:, i]
        for b in range(0, n, BLOCK):
            pb = p[b:b + BLOCK]; wb = w[b:b + BLOCK]; gb = g[b:b + BLOCK]; Lb = L[b:b + BLOCK]; Ub = U[b:b + BLOCK]
            over = f(-1e30); cb = c * factor[b // BLOCK, i]
            for j in range(BLOCK):
                x = pb[j] + t * wb[j]
                y = wb[j] - cb * f(gb[j])
                pb[j] = x; wb[j] = y
                h = x + best * y
                over = fast_max(over, fast_max(h - Ub[j], Lb[j] - h))
            if over > zero:
                for j in range(BLOCK):
                    y = wb[j]
                    if y > zero: z = (Ub[j] - pb[j]) / y
                    elif y < zero: z = (Lb[j] - pb[j]) / y
                    else: continue
                    if z < best: best = z; hit = b + j
        if last >= 0: p[last] = wall
        if hit < 0:
            for j in range(n): p[j] += f(left) * w[j]
            return hits
        if hits >= max_reflections: return -1
        t = best if best > zero else zero
        i = hit; last = hit; c = f(2) * w[hit]; wall = U[hit] if w[hit] > zero else L[hit]; hits += 1
        for a in range(BIG):                   # the largest entries; p gets back what the next move would take from it
            d = c * big[a, i]; j = where[a, i]; w[j] -= d; p[j] += t * d


@nb.njit(error_model="numpy", nogil=True)
def walk16(p, w, T, M, L, U, max_reflections):
    """walk() with M = pack(C) and a float32 state: half of the memory traffic. About 1,000 reflections leave the mass balance by 3e-3 to 3e-2,
    so use it only with the repair after every draw."""
    n = p.shape[0]; p4 = np.empty(n, np.float32); w4 = np.empty(n, np.float32); L4 = np.empty(n, np.float32); U4 = np.empty(n, np.float32)
    for j in range(n): p4[j] = p[j]; w4[j] = w[j]; L4[j] = L[j] * (1 - 1.2e-7); U4[j] = U[j] * (1 - 1.2e-7)      # walls rounded inwards
    hits = path16(p4, w4, T, M, L4, U4, max_reflections)
    for j in range(n): p[j] = p4[j]
    return hits


@nb.njit(parallel=True)
def pack(C):
    """int16 entries with one float32 factor per block and column, and the BIG largest entries of every column apart (value and row)."""
    n = C.shape[0]; small = np.empty((n, n), np.int16).T; factor = np.empty((n, n // BLOCK), np.float32).T
    big = np.empty((n, BIG), np.float32).T; where = np.empty((n, BIG), np.int64).T
    for i in nb.prange(n):
        c = C[:, i].astype(np.float64); top = np.argsort(-np.abs(c))[:BIG]
        for a in range(BIG): big[a, i] = c[top[a]]; where[a, i] = top[a]; c[top[a]] = 0.0
        for b in range(n // BLOCK):
            part = c[b * BLOCK:(b + 1) * BLOCK]; s = np.float32(max(np.abs(part).max(), 1e-30) / 32767.0); factor[b, i] = s
            for j in range(BLOCK): small[b * BLOCK + j, i] = np.int16(np.rint(part[j] / s))
    return small, factor, big, where


# ---------------------------------------------------------------- before the walk

def eliminate(S, v, fixed):
    """Use up, in exact fractions, every mass balance with one or two remaining fluxes. v: strictly interior point; fixed: fluxes that are constant.
    Assumes S v = 0; for another b start rhs with exact(b[i]).
    Returns the remaining rows R x = b, the fluxes that x stands for, and member, slope, offset with v = offset + slope * x[member]."""
    exact = lambda z: Fraction(repr(float(z))); S = sp.coo_matrix(S); rows, nr = S.shape
    row = [{} for _ in range(rows)]; col = {j: {} for j in np.flatnonzero(~fixed).tolist()}; rhs = [Fraction(0)] * rows
    for i, j, z in zip(S.row.tolist(), S.col.tolist(), S.data.tolist()):
        if z == 0: continue
        if fixed[j]: rhs[i] -= exact(z) * exact(v[j])
        else: row[i][j] = col[j][i] = exact(z)
    member = np.full(nr, -1); slope = np.zeros(nr); offset = np.where(fixed, v, 0.0)
    group = {j: [(j, Fraction(1), Fraction(0))] for j in col}; todo = [i for i in range(rows) if len(row[i]) <= 2]
    while todo:
        i = todo.pop()
        if len(row[i]) == 1:                               # one flux left: it is constant
            (a, sa), = row[i].items(); x = rhs[i] / sa
            for q, z in col.pop(a).items():
                rhs[q] -= z * x; del row[q][a]
                if len(row[q]) <= 2: todo.append(q)
            for j, s, o in group.pop(a): offset[j] = float(o + s * x)
        elif len(row[i]) == 2:                             # two fluxes left: b = o0 + s0 * a
            (a, sa), (b, sb) = row[i].items()
            if len(col[a]) < len(col[b]): a, sa, b, sb = b, sb, a, sa
            s0 = -sa / sb; o0 = rhs[i] / sb
            for q, z in col.pop(b).items():
                rhs[q] -= z * o0; del row[q][b]; new = row[q].get(a, 0) + z * s0
                if new: row[q][a] = col[a][q] = new
                elif a in row[q]: del row[q][a], col[a][q]
                if len(row[q]) <= 2: todo.append(q)
            group[a] += [(j, s * s0, o + s * o0) for j, s, o in group.pop(b)]
    rest = sorted(col); live = [i for i in range(rows) if row[i]]; place = {j: a for a, j in enumerate(rest)}
    for a, first in enumerate(rest):
        for j, s, o in group[first]: member[j] = a; slope[j] = float(s); offset[j] = float(o)
    R = sp.csr_matrix(([float(z) for i in live for z in row[i].values()], ([k for k, i in enumerate(live) for _ in row[i]], [place[j] for i in live for j in row[i]])), shape=(len(live), len(rest)))
    return R, np.array([float(rhs[i]) for i in live]), np.array(rest), member, slope, offset


def factor(H):
    """Sparse Cholesky factorisation through SuperLU in symmetric mode, minimum-degree order."""
    return splu(sp.csc_matrix(H), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))


def centre(R, b, x, member, slope, offset, lb, ub):
    """Analytic centre by damped Newton steps, with one barrier term for every ORIGINAL bound (one per merged interval mixes worse).
    Returns A, x0, scale and the bounds of e."""
    size = np.sqrt(np.asarray(R.multiply(R).sum(axis=1)).ravel()); R = sp.csr_matrix(sp.diags(1 / size) @ R); b = b / size
    _, order, rank, _ = dpstrf((R @ R.T).toarray(), tol=1e-12); keep = np.sort(order[:rank] - 1); R = R[keep]; b = b[keep]      # independent rows
    j = np.flatnonzero(member >= 0); m = member[j]; n = R.shape[1]; lo, up = np.sort([(lb[j] - offset[j]) / slope[j], (ub[j] - offset[j]) / slope[j]], axis=0)
    lower = np.full(n, -np.inf); np.maximum.at(lower, m, lo); upper = np.full(n, np.inf); np.minimum.at(upper, m, up); x = x.copy()
    hessian = lambda: np.bincount(m, 1 / (x[m] - lo) ** 2 + 1 / (up - x[m]) ** 2, n)
    for turn in range(60):
        g = np.bincount(m, 1 / (up - x[m]) - 1 / (x[m] - lo), n); D = hessian(); F = factor(R.multiply(1 / D) @ R.T)
        r = b - R @ x; dx = -(g + R.T @ F.solve(-(R @ (g / D)) - r)) / D; dx += (R.T @ F.solve(r - R @ dx)) / D
        decrement = np.sqrt((D * dx * dx).sum())
        with np.errstate(divide="ignore", invalid="ignore"): room = np.nanmin(np.where(dx > 0, (upper - x) / dx, np.where(dx < 0, (lower - x) / dx, np.inf)))
        step = 1.0 if decrement < 0.25 else 1 / (1 + decrement)
        if decrement > 1: step = max(step, min(1.0, 0.5 * room))
        x += min(step, 0.95 * room) * dx
        if decrement < 0.05: break
    else: raise ArithmeticError("the centre was not reached")
    for turn in range(3): x += (R.T @ F.solve(b - R @ x)) / D
    scale = 1 / np.sqrt(hessian()); return sp.csr_matrix(R.multiply(scale)), x, scale, (lower - x) / scale, (upper - x) / scale


@nb.njit(**FAST)
def project(e, Ap, Ai, Ax, order, Fp, Fi, Fx):
    """Orthogonal projection of every column of e onto A e = 0: e -= A^T (F F^T)^-1 A e, repeated until only rounding is left."""
    m = len(order); k = e.shape[1]; y = np.empty((m, k)); size = 0.0; before = 0.0
    for a in range(e.shape[0]):
        for q in range(k): size += e[a, q] * e[a, q]
    for turn in range(30):
        for r in range(m):                                  # y = A e, rows in the order of the factor
            yr = y[r]; yr[:] = 0.0
            for s in range(Ap[order[r]], Ap[order[r] + 1]):
                a = Ax[s]; er = e[Ai[s]]
                for q in range(k): yr[q] += a * er[q]
        change = 0.0                                        # squared length of this correction
        for c in range(m):                                  # F z = y
            yc = y[c]; a = 1.0 / Fx[Fp[c]]
            for q in range(k): yc[q] *= a; change += yc[q] * yc[q]
            for s in range(Fp[c] + 1, Fp[c + 1]):
                a = Fx[s]; yr = y[Fi[s]]
                for q in range(k): yr[q] -= a * yc[q]
        for c in range(m - 1, -1, -1):                      # F^T y = z
            yc = y[c]
            for s in range(Fp[c] + 1, Fp[c + 1]):
                a = Fx[s]; yr = y[Fi[s]]
                for q in range(k): yc[q] -= a * yr[q]
            a = 1.0 / Fx[Fp[c]]
            for q in range(k): yc[q] *= a
        for r in range(m):                                  # e -= A^T y
            yr = y[r]
            for s in range(Ap[order[r]], Ap[order[r] + 1]):
                a = Ax[s]; er = e[Ai[s]]
                for q in range(k): er[q] -= a * yr[q]
        if turn > 0 and (change * change <= 1e-28 * size * before or change > 0.1 * before): break
        before = change


def projector(A):
    """Arguments of project(): the rows of A scaled to unit length (CSR) and the sparse Cholesky factor F of A A^T, diagonal first in each column."""
    A = sp.csr_matrix(A); A = sp.csr_matrix(sp.diags(1 / np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())) @ A); lu = factor(A @ A.T); pivots = lu.U.diagonal()
    if (lu.perm_r != lu.perm_c).any() or pivots.min() <= 0: raise ArithmeticError("the mass-balance rows are not independent")
    F = sp.csc_matrix(lu.L @ sp.diags(np.sqrt(pivots))); F.sort_indices(); i = np.int64
    return A.indptr.astype(i), A.indices.astype(i), A.data, np.argsort(lu.perm_c).astype(i), F.indptr.astype(i), F.indices.astype(i), F.data


@nb.njit(parallel=True)
def projected_units(n, basis):
    """The projector as a dense matrix: row a is the projection of unit vector a."""
    P = np.empty((n, n))
    for b in nb.prange((n + 63) // 64):
        a = 64 * b; k = min(64, n - a); e = np.zeros((n, k))
        for q in range(k): e[a + q, q] = 1.0
        project(e, *basis)
        for j in range(n):
            for q in range(k): P[a + q, j] = e[j, q]
    return P


def prepare(A, lower, upper):
    """A: independent mass-balance rows in metric coordinates; lower < 0 < upper: bounds of e. Returns C, L, U, basis, maps."""
    nx = A.shape[1]; basis = projector(A); P = projected_units(nx, basis)
    if abs(np.trace(P) - (nx - A.shape[0])) > 1e-6: raise ArithmeticError("the trace of the projector differs from the dimension")
    length = np.sqrt(np.einsum("ij,ij->i", P, P))           # accurate also for fluxes that hardly vary; the diagonal of P is not
    row = np.flatnonzero(length > 1e-12); P = P[np.ix_(row, row)] / length[row, None] / length[None, row]
    i, j = np.nonzero(np.triu(np.abs(P) > 1 - 1e-7, 1))      # fully coupled fluxes have proportional rows
    same = np.array([np.linalg.norm(P[a] - np.sign(P[a, b]) * P[b]) < 1e-8 for a, b in zip(i, j)], bool)
    m, lab = connected_components(sp.coo_matrix((np.ones(same.sum()), (i[same], j[same])), shape=P.shape), directed=False)
    best = np.lexsort((-length[row], lab)); rep = best[np.r_[True, lab[best][1:] != lab[best][:-1]]]   # the flux of each class that varies most
    val = np.sign(P[np.arange(len(row)), rep[lab]]) * length[row]
    n = -(-m // BLOCK) * BLOCK; C = np.zeros((n, n), np.float32, order="F"); C[:m, :m] = P[np.ix_(rep, rep)]; C[np.arange(m), np.arange(m)] = 1
    ends = np.sort([lower[row] / val, upper[row] / val], axis=0)
    L = np.full(n, -1e30); np.maximum.at(L, lab, ends[0]); U = np.full(n, 1e30); np.minimum.at(U, lab, ends[1])   # one interval per class
    return C, L, U, basis, (row, lab.astype(np.int64), val, row[rep], 1 / length[row[rep]])


# ---------------------------------------------------------------- the chains

def chain_with(walk):
    @nb.njit(error_model="numpy", nogil=True)
    def run_chain(rng, p, draws, T, C, L, U, basis, maps, out, max_reflections):
        """One chain without returning to Python. For every draw: direction, path, repair. out[s] = draw s; nothing is kept if out has no rows.
        Returns the reflections (-1: a path did not end), the draws that had to be pulled back and the largest pull-back."""
        row, lab, val, rep, inv = maps
        n = p.shape[0]; m = len(rep); fluxes = max(basis[1].max(), row.max()) + 1; total = 0; pulled = 0; largest = 0.0
        w = np.zeros(n); one = np.empty((fluxes, 1)); many = np.empty((fluxes, 32))
        for s in range(draws):
            if s % 32 == 0:
                for a in range(fluxes):
                    for q in range(32): many[a, q] = rng.standard_normal()
                project(many, *basis)
            for a in range(m): w[a] = many[rep[a], s % 32] * inv[a]
            for a in range(m, n): w[a] = 0.0
            r = walk(p, w, T, C, L, U, max_reflections)
            if r < 0: return -1, pulled, largest
            total += r
            one[:] = 0.0                                    # repair: back to the mass balance ...
            for a in range(len(row)): one[row[a], 0] = val[a] * p[lab[a]]
            project(one, *basis); shrink = 1.0
            for a in range(m):
                q = one[rep[a], 0] * inv[a]; p[a] = q
                shrink = max(shrink, q / U[a] if q > 0.0 else q / L[a])
            if shrink > 1.0:                                # ... and, if a wall was crossed, back towards the centre ...
                pulled += 1; largest = max(largest, shrink - 1.0)
                for a in range(fluxes): one[a, 0] = rng.standard_normal()
                project(one, *basis); far = 1e300; near = -1e300
                for a in range(m):
                    p[a] /= shrink; y = one[rep[a], 0] * inv[a]; w[a] = y
                    if y > 0.0: far = min(far, (U[a] - p[a]) / y); near = max(near, (L[a] - p[a]) / y)
                    elif y < 0.0: far = min(far, (L[a] - p[a]) / y); near = max(near, (U[a] - p[a]) / y)
                c = near + (far - near) * rng.random()      # ... with one step along a random chord, so that no draw stays on a wall
                for a in range(m): p[a] += c * w[a]
            if out.shape[0] > 0:
                for a in range(m): out[s, a] = p[a]
        return total, pulled, largest
    return run_chain


run_chain, run_chain16 = chain_with(walk), chain_with(walk16)


def one_cpu_per_fast_core():      # Linux; an empty list means: do not pin
    try:
        cores = {}
        for cpu in sorted(os.sched_getaffinity(0)):
            d = f"/sys/devices/system/cpu/cpu{cpu}/"
            cores.setdefault(open(d + "topology/thread_siblings_list").read(), (int(open(d + "cpufreq/cpuinfo_max_freq").read()), cpu))
        top = max(f for f, _ in cores.values())
        return [cpu for f, cpu in cores.values() if f > 0.9 * top]
    except (OSError, AttributeError):
        return []


def sample(C, L, U, basis, maps, draws, burn_in, seed, chains=8, threads=None, T=4.0, max_reflections=60000, dtype=np.float64):
    """chains x draws x classes; C is the float32 matrix or pack(matrix). The result depends on the seed, not on the number of threads."""
    m = len(maps[3]); out = np.empty((chains, draws, m), dtype); nothing = np.empty((0, m), dtype); run = run_chain16 if isinstance(C, tuple) else run_chain
    cpus = one_cpu_per_fast_core()[:threads]; queue = list(cpus); threads = threads or len(cpus) or os.cpu_count()
    def pin():
        if queue: os.sched_setaffinity(0, {queue.pop()})
    def chain(a, seq):
        rng = np.random.Generator(np.random.PCG64(seq)); p = np.zeros(len(L))
        first = run(rng, p, burn_in, T, C, L, U, basis, maps, nothing, max_reflections)
        rest = run(rng, p, draws, T, C, L, U, basis, maps, out[a], max_reflections)
        if min(first[0], rest[0]) < 0: raise RuntimeError("a path did not end within max_reflections: numerically unhealthy")
        return first[0] + rest[0], first[1] + rest[1], max(first[2], rest[2])
    with ThreadPoolExecutor(min(chains, threads), initializer=pin) as pool:
        info = list(pool.map(chain, range(chains), np.random.SeedSequence(seed).spawn(chains)))
    return out, sum(i[0] for i in info), sum(i[1] for i in info), max(i[2] for i in info)


def fluxes(draws, maps, x0, scale, member, slope, offset):
    """Class coordinates (..., classes) back to all original fluxes (..., reactions)."""
    row, lab, val = maps[:3]; x = np.broadcast_to(x0, draws.shape[:-1] + x0.shape).copy(); x[..., row] += (scale[row] * val) * draws[..., lab]
    return offset + slope * x[..., member]


# Use, with S, lb, ub, a strictly interior point v and the mask "fixed" of the constant fluxes (I ran it with NUMBA_NUM_THREADS=8):
#   R, b, rest, *back = eliminate(S, v, fixed)
#   A, x0, scale, lower, upper = centre(R, b, v[rest], *back, lb, ub)
#   C, L, U, basis, maps = prepare(A, lower, upper)
#   draws, reflections, pulled_back, largest = sample(pack(C), L, U, basis, maps, draws=1000, burn_in=200, seed=1)   # C instead of pack(C): reference kernel
#   v_draws = fluxes(draws[0], maps, x0, scale, *back)                                                              # draws x reactions

