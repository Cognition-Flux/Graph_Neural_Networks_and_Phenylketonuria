"""Cheap comparators on the defect atlas (CPU): what the graph network has to beat.

Per (defect, marker) pair, topology-only features:
  shortest reaction distance from R to the marker exchange (currency-free graph, and full graph), random walk with
  restart score from R (restart 0.3), reverse personalised PageRank (marker -> R), |R|, log z, orientation, mean
  degree of R, transport share, majority subsystem (one-hot of the 30 largest), mean flow-through Forman curvature
  of R, marker identity (one-hot) and log W.
Models: ridge, random forest, histogram gradient boosting (small validation grids), one per arm; plus no-effect,
training mean, subsystem mean, a propagation ranking (retrieval only) and an LP-informed tree (+ flux through R in
the wild-type optimum for the marker).
"""

from __future__ import annotations

from collections import Counter, deque
from typing import Any

import numpy as np
import scipy.sparse as sp

from pku_wbm.screen import perturb

from .data import Atlas
from .graph import GraphData


def forman_flow_through(S: sp.csc_matrix) -> np.ndarray:
    """F(e) = |tail| + |head| - sum_{i in tail} in(i) - sum_{j in head} out(j) per reaction (tail = substrates)."""
    S = sp.csc_matrix(S)
    Sr = sp.csr_matrix(S)
    indeg = np.asarray((Sr > 0).sum(axis=1)).ravel()      # reactions producing the metabolite
    outdeg = np.asarray((Sr < 0).sum(axis=1)).ravel()     # reactions consuming it
    out = np.zeros(S.shape[1])
    for j in range(S.shape[1]):
        idx = S.indices[S.indptr[j]:S.indptr[j + 1]]
        v = S.data[S.indptr[j]:S.indptr[j + 1]]
        tail, head = idx[v < 0], idx[v > 0]
        out[j] = len(tail) + len(head) - indeg[tail].sum() - outdeg[head].sum()
    return out


def _bfs(adj: sp.csr_matrix, sources, cap: int = 10) -> np.ndarray:
    dist = np.full(adj.shape[0], cap + 1, np.int16)
    q = deque()
    for s in sources:
        dist[s] = 0
        q.append(s)
    while q:
        r = q.popleft()
        if dist[r] >= cap:
            continue
        for x in adj.indices[adj.indptr[r]:adj.indptr[r + 1]]:
            if dist[x] > dist[r] + 1:
                dist[x] = dist[r] + 1
                q.append(x)
    return dist


def rwr(adj: sp.csr_matrix, P0: np.ndarray, restart: float = 0.3, iters: int = 50) -> np.ndarray:
    deg = np.asarray(adj.sum(axis=0)).ravel()
    W = adj @ sp.diags(1 / np.maximum(deg, 1))
    P = P0.copy()
    for _ in range(iters):
        P = (1 - restart) * (W @ P) + restart * P0
    return P


def pair_features(g: GraphData, atlas: Atlas, wt_flux: np.ndarray | None = None) -> tuple[np.ndarray, list[str]]:
    """(n_defects, K, F) feature tensor."""
    S = g.S
    cur = perturb.currency_metabolites(S)
    adj_free = perturb.reaction_adjacency(S, cur)
    adj_full = perturb.reaction_adjacency(S, [])
    forman = forman_flow_through(S)
    deg = np.diff(sp.csc_matrix(S).indptr)
    D = atlas.defects
    n, K = len(D), len(atlas.markers)
    P0 = np.zeros((S.shape[1], n))
    for i, d in enumerate(D):
        P0[d["rxns"], i] = 1 / len(d["rxns"])
    walk = rwr(adj_free, P0)                                     # (rxn, defect)
    Q0 = np.zeros((S.shape[1], K))
    Q0[atlas.markers, np.arange(K)] = 1
    rev = rwr(adj_free, Q0)                                      # (rxn, marker)
    subs = [Counter(g.rxn_subsystem[r] for r in d["rxns"]).most_common(1)[0][0] for d in D]
    top = [s for s, _ in Counter(subs).most_common(30)]
    feats, names = [], []
    dist_free = np.stack([_bfs(adj_free, d["rxns"])[atlas.markers] for d in D]).astype(float)
    dist_full = np.stack([_bfs(adj_full, d["rxns"])[atlas.markers] for d in D]).astype(float)
    feats += [dist_free, dist_full, np.log10(walk[atlas.markers].T + 1e-12),
              np.log10(np.stack([rev[d["rxns"]].mean(0) for d in D]) + 1e-12)]
    names += ["dist_free", "dist_full", "log_rwr", "log_rev_ppr"]
    per_def = np.c_[[len(d["rxns"]) for d in D], [np.log1p(d["z"]) for d in D], [d["s"] for d in D],
                    [np.log1p(deg[d["rxns"]].mean()) for d in D], [g.Xr[d["rxns"], 11].mean() for d in D],
                    [forman[d["rxns"]].mean() for d in D]]
    per_def = np.c_[per_def, np.array([[float(s == t) for t in top] for s in subs])]
    names += ["n_rxns", "log_z", "orient", "log_deg", "transport_share", "forman"] + [f"sub_{t}" for t in top]
    feats.append(np.repeat(per_def[:, None, :], K, axis=1))
    per_mk = np.c_[np.eye(K), np.log1p(g.marker_W[:K])[:, None]]
    names += [f"marker_{k}" for k in range(K)] + ["log_W"]
    feats.append(np.repeat(per_mk[None], n, axis=0))
    if wt_flux is not None:                                       # (K, n_rxn): wild-type optimum per marker
        flow = np.stack([np.abs(wt_flux[:, d["rxns"]]).sum(1) for d in D])
        feats.append(np.log1p(flow)[..., None])
        names.append("wt_flux_through_R")
    X = np.concatenate([f if f.ndim == 3 else f[..., None] for f in feats], axis=-1)
    return X.astype(np.float32), names


def _fit_predict(model_name: str, X: np.ndarray, y: np.ndarray, tr: np.ndarray, va: np.ndarray, seed: int) -> tuple[np.ndarray, dict]:
    from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
    from sklearn.linear_model import Ridge
    n, K, F = X.shape
    Xtr, ytr = X[tr].reshape(-1, F), y[tr].reshape(-1)
    Xva, yva = X[va].reshape(-1, F), y[va].reshape(-1)
    ok_tr, ok_va = np.isfinite(ytr), np.isfinite(yva)
    if model_name == "ridge":
        grid = [{"alpha": a} for a in (0.1, 1.0, 10.0, 100.0)]
        make = lambda p: Ridge(**p)
    elif model_name == "rf":
        grid = [{"max_features": m} for m in (0.3, 1.0)]
        make = lambda p: RandomForestRegressor(n_estimators=300, min_samples_leaf=2, n_jobs=8, random_state=seed, **p)
    else:
        grid = [{"learning_rate": lr, "max_leaf_nodes": ml} for lr in (0.05, 0.1) for ml in (15, 31)]
        make = lambda p: HistGradientBoostingRegressor(max_iter=500, early_stopping=True, validation_fraction=0.1,
                                                       random_state=seed, **p)
    best, best_p = np.inf, None
    for p in grid:
        m = make(p).fit(Xtr[ok_tr], ytr[ok_tr])
        err = float(np.mean((m.predict(Xva[ok_va]) - yva[ok_va]) ** 2))
        if err < best:
            best, best_p = err, p
    m = make(best_p).fit(np.r_[Xtr[ok_tr], Xva[ok_va]], np.r_[ytr[ok_tr], yva[ok_va]])
    pred = np.clip(m.predict(X.reshape(-1, F)).reshape(n, K), -1, 1)
    return pred, {"params": best_p, "val_mse": best}


def run_baselines(g: GraphData, atlas: Atlas, seed: int, wt_flux: np.ndarray | None = None) -> dict[str, Any]:
    """Predicted (h, d) for every defect under every baseline."""
    tr = np.asarray(atlas.sets["train"])
    va = np.asarray(atlas.sets["val"])
    n, K = atlas.h.shape
    out: dict[str, Any] = {}
    out["no_effect"] = (np.ones((n, K)), np.ones((n, K)))
    out["train_mean"] = (np.tile(np.nanmean(atlas.h[tr], 0), (n, 1)), np.tile(np.nanmean(atlas.d[tr], 0), (n, 1)))
    subs = [Counter(g.rxn_subsystem[r] for r in d["rxns"]).most_common(1)[0][0] for d in atlas.defects]
    hm, dm = out["train_mean"]
    hs, ds = hm.copy(), dm.copy()
    for s in set(subs):
        members = [i for i in tr if subs[i] == s]
        if members:
            rows = [i for i in range(n) if subs[i] == s]
            hs[rows] = np.nanmean(atlas.h[members], 0)
            ds[rows] = np.nanmean(atlas.d[members], 0)
    out["subsystem_mean"] = (hs, ds)
    X, names = pair_features(g, atlas)
    info = {}
    for name in ("ridge", "rf", "hgb"):
        ph, ih = _fit_predict(name, X, atlas.h, tr, va, seed)
        pd_, id_ = _fit_predict(name, X, atlas.d, tr, va, seed)
        out[name] = (ph, pd_)
        info[name] = {"h": ih, "d": id_}
    if wt_flux is not None:
        X2, _ = pair_features(g, atlas, wt_flux)
        best = min(("ridge", "rf", "hgb"), key=lambda k: info[k]["h"]["val_mse"] + info[k]["d"]["val_mse"])
        ph, _ = _fit_predict(best, X2, atlas.h, tr, va, seed)
        pd_, _ = _fit_predict(best, X2, atlas.d, tr, va, seed)
        out["lp_informed_tree"] = (ph, pd_)
        info["lp_informed_tree"] = {"base": best}
    col = names.index("log_rwr")
    out["_propagation_score"] = X[:, :, col]                     # retrieval ranking only
    out["_info"] = info
    out["_feature_names"] = names
    return out
