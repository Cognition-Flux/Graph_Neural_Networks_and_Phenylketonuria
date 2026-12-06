"""Metrics on the gene-specific residual E (and the arms), shared by validation and the final locked evaluation.

All functions take (rows x markers) arrays over the same rows; NaN entries are ignored.
"""

from __future__ import annotations

from typing import Callable, Sequence

import numpy as np


def residual_skill(E: np.ndarray, Ehat: np.ndarray, w0: float | None = None) -> float:
    """1 - sum (Ehat - E)^2 / sum E^2, pooled over all finite pairs; weights |E| + w0 when w0 is given."""
    ok = np.isfinite(E) & np.isfinite(Ehat)
    e, eh = E[ok], Ehat[ok]
    w = np.ones_like(e) if w0 is None else np.abs(e) + w0
    den = float(np.sum(w * e ** 2))
    return 1.0 - float(np.sum(w * (eh - e) ** 2)) / den if den > 0 else np.nan


def _ap(y: np.ndarray, score: np.ndarray) -> float:
    order = np.argsort(-score, kind="stable")
    y = y[order]
    tp = np.cumsum(y)
    prec = tp / np.arange(1, len(y) + 1)
    return float(np.sum(prec * y) / max(y.sum(), 1))


def response_ap(E: np.ndarray, Ehat: np.ndarray, thr: float = 0.05) -> float:
    """Per row: average precision of |Ehat| for positives |E| >= thr; macro-average over rows with a positive."""
    aps = []
    for e, eh in zip(E, Ehat):
        ok = np.isfinite(e) & np.isfinite(eh)
        y = (np.abs(e[ok]) >= thr).astype(float)
        if y.sum() == 0:
            continue
        aps.append(_ap(y, np.round(np.abs(eh[ok]), 12)))
    return float(np.mean(aps)) if aps else np.nan


def positive_rate(E: np.ndarray, thr: float = 0.05) -> float:
    rates = []
    for e in E:
        ok = np.isfinite(e)
        y = np.abs(e[ok]) >= thr
        if y.any():
            rates.append(y.mean())
    return float(np.mean(rates)) if rates else np.nan


def sign_accuracy(E: np.ndarray, Ehat: np.ndarray, thr: float = 0.05) -> float:
    ok = np.isfinite(E) & np.isfinite(Ehat) & (np.abs(E) >= thr)
    return float(np.mean(np.sign(E[ok]) == np.sign(Ehat[ok]))) if ok.any() else np.nan


def r2(y: np.ndarray, yhat: np.ndarray) -> float:
    ok = np.isfinite(y) & np.isfinite(yhat)
    den = float(np.sum((y[ok] - y[ok].mean()) ** 2))
    return 1 - float(np.sum((yhat[ok] - y[ok]) ** 2)) / den if den > 0 else np.nan


def signature_ranks(Ehat_rows: np.ndarray, own: Sequence[int], E_all: np.ndarray, twins: Sequence[int]) -> np.ndarray:
    """Rank (1 = best) of each row's own true signature among all defects, by cosine to its prediction.

    twins: group id per defect in E_all; identical-label twins are collapsed (one entry per group). Ties are counted
    pessimistically. Rows whose true residual has norm < 1e-6 get NaN."""
    A = np.nan_to_num(E_all)
    norms = np.linalg.norm(A, axis=1)
    twins = np.asarray(twins)
    ranks = np.full(len(own), np.nan)
    for k, (eh, i) in enumerate(zip(np.nan_to_num(Ehat_rows), own)):
        if norms[i] < 1e-6 or np.linalg.norm(eh) < 1e-12:
            continue
        cos = A @ eh / (norms * np.linalg.norm(eh) + 1e-12)
        best = {}
        for j, c in enumerate(cos):
            if norms[j] < 1e-6:
                continue
            g = int(twins[j])
            best[g] = max(best.get(g, -np.inf), c)
        own_c = best[int(twins[i])]
        ranks[k] = 1 + sum(1 for g, c in best.items() if g != int(twins[i]) and c >= own_c)
    return ranks


def nearest(Ehat_row: np.ndarray, E_all: np.ndarray, k: int, exclude: Sequence[int] = ()) -> list[int]:
    A = np.nan_to_num(E_all)
    eh = np.nan_to_num(Ehat_row)
    cos = A @ eh / (np.linalg.norm(A, axis=1) * np.linalg.norm(eh) + 1e-12)
    cos[list(exclude)] = -np.inf
    return np.argsort(-cos)[:k].tolist()


def triage(d: np.ndarray, dhat: np.ndarray, uncertified: np.ndarray, budget: float = 0.5, tol: float = 1e-5) -> dict[str, float]:
    """Among uncertified defect-arm pairs, the share of responders (|d - 1| > tol) found by solving the top budget
    fraction ranked by |dhat - 1|; and the oracle's ceiling min(1, budget / f)."""
    ok = uncertified & np.isfinite(d) & np.isfinite(dhat)
    resp = np.abs(d[ok] - 1) > tol
    if resp.sum() == 0:
        return {"recall": np.nan, "oracle": np.nan, "f": 0.0}
    score = np.abs(dhat[ok] - 1)
    k = int(round(budget * ok.sum()))
    top = np.argsort(-score, kind="stable")[:k]
    f = float(resp.mean())
    return {"recall": float(resp[top].sum() / resp.sum()), "oracle": min(1.0, budget / f), "f": f}


def bootstrap(fn: Callable[[np.ndarray], float], rows: np.ndarray, n: int = 2000, seed: int = 0) -> np.ndarray:
    """Distribution of fn(resampled rows); fn recomputes pooled quantities on the resample."""
    rng = np.random.default_rng(seed)
    rows = np.asarray(rows)
    return np.array([fn(rows[rng.integers(0, len(rows), len(rows))]) for _ in range(n)])


def ci(x: np.ndarray, q: float = 0.95) -> tuple[float, float]:
    a = (1 - q) / 2
    return float(np.nanquantile(x, a)), float(np.nanquantile(x, 1 - a))
