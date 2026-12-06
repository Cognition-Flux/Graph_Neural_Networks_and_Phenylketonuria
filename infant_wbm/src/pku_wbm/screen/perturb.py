"""Random perturbations for mid-training (L2) and candidate reactions for explanation ground truth (L4).

L2: connected reaction sets of size 1..6, grown through shared non-currency metabolites from a random active seed
reaction, each either closed or forced to 0.75 x its maximal oriented flux. Reactions that belong to any
non-training defect, the exam subsystems, the boundary or the biomass reaction are never touched, so mid-training
cannot see the exam or a test defect.
"""

from __future__ import annotations

from collections import deque
from typing import Any, Sequence

import numpy as np
import scipy.sparse as sp

from . import protocol as P


def currency_metabolites(S: sp.csc_matrix, top: int = 25) -> np.ndarray:
    deg = np.diff(sp.csr_matrix(S).indptr)
    return np.argsort(-deg)[:top]


def reaction_adjacency(S: sp.csc_matrix, currency: Sequence[int]) -> sp.csr_matrix:
    """Reaction x reaction adjacency through shared metabolites, currency metabolites removed."""
    B = sp.csr_matrix(S, copy=True)
    B.data = np.ones_like(B.data)
    keep = np.ones(B.shape[0], bool)
    keep[list(currency)] = False
    B = B[keep]
    A = (B.T @ B).tocsr()
    A.setdiag(0)
    A.eliminate_zeros()
    A.data[:] = 1
    return A


def sample_sets(adj: sp.csr_matrix, allowed: np.ndarray, n: int, size: tuple[int, int], seed: int) -> list[tuple[int, ...]]:
    rng = np.random.default_rng(seed)
    pool = np.flatnonzero(allowed)
    out, seen = [], set()
    tries = 0
    while len(out) < n and tries < 50 * n:
        tries += 1
        k = int(rng.integers(size[0], size[1] + 1))
        cur = [int(rng.choice(pool))]
        while len(cur) < k:
            nb = set()
            for r in cur:
                nb.update(adj.indices[adj.indptr[r]:adj.indptr[r + 1]].tolist())
            nb = [x for x in nb if allowed[x] and x not in cur]
            if not nb:
                break
            cur.append(int(rng.choice(nb)))
        key = tuple(sorted(cur))
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def bfs_distances(adj: sp.csr_matrix, sources: Sequence[int], max_steps: int) -> dict[int, int]:
    dist = {int(s): 0 for s in sources}
    q = deque(dist)
    while q:
        r = q.popleft()
        if dist[r] >= max_steps:
            continue
        for x in adj.indices[adj.indptr[r]:adj.indptr[r + 1]]:
            x = int(x)
            if x not in dist:
                dist[x] = dist[r] + 1
                q.append(x)
    return dist


def near_candidates(adj: sp.csr_matrix, rxns: Sequence[int], marker: int, exclude: set[int], k: int, steps: int,
                    rng: np.random.Generator) -> list[int]:
    d = bfs_distances(adj, list(rxns) + [marker], steps)
    cand = [(dist, rng.random(), r) for r, dist in d.items() if r not in exclude]
    cand.sort()
    return [r for _, _, r in cand[:k]]
