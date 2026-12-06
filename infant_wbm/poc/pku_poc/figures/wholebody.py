"""The infant whole-body network as an "organ wheel": each organ's subnetwork laid out on its own (igraph), placed on
a ring, with the shared biofluid compartments (blood, urine, lumen, diet) at the hub. Every incidence is drawn and
aggregated by datashader, coloured by organ system (8 hues; hub in neutral grey)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import scipy.sparse as sp

from ..data import load_graph
from .style import NEUTRAL, ORGAN_SYSTEM, ORGAN_SYSTEMS, SYSTEM_COLOR


def _layout(n: int, edges: np.ndarray, seed: int) -> np.ndarray:
    import igraph as ig
    if n == 0:
        return np.zeros((0, 2))
    G = ig.Graph(n=n, edges=edges.tolist() if len(edges) else [])
    import random
    random.seed(seed)
    lay = G.layout_drl() if n > 2500 else G.layout_fruchterman_reingold(niter=400)
    xy = np.asarray(lay.coords, float)
    xy -= np.median(xy, 0)
    r = np.quantile(np.linalg.norm(xy, axis=1), 0.98) + 1e-9
    xy /= r
    nrm = np.linalg.norm(xy, axis=1)
    xy[nrm > 1] /= nrm[nrm > 1, None]
    return xy


def organ_wheel(run: str | Path, cache: Path) -> dict:
    if cache.exists():
        d = np.load(cache, allow_pickle=False)
        return {k: d[k] for k in d.files}
    g = load_graph(str(run), "wholebody")
    S = sp.coo_matrix(g.S)
    n_r, n_m = g.n_rxns, g.n_mets
    org_r, org_m = np.array(g.organ_r), np.array(g.organ_m)
    order = [o for s in ORGAN_SYSTEMS for o in ORGAN_SYSTEMS[s] if o in set(org_r)]
    pos_r, pos_m = np.zeros((n_r, 2)), np.zeros((n_m, 2))
    radius, centre = {}, {}
    sizes = {o: int((org_r == o).sum() + (org_m == o).sum()) for o in order}
    rad = {o: np.sqrt(sizes[o]) for o in order}
    hub_r, hub_m = np.flatnonzero(org_r == ""), np.flatnonzero(org_m == "")
    r_hub = np.sqrt(len(hub_r) + len(hub_m))
    gap = 0.08 * np.mean(list(rad.values()))
    circ = sum(2 * rad[o] + gap for o in order)
    R = max(circ / (2 * np.pi), r_hub + max(rad.values()) + 3 * gap)
    theta = 0.0
    for o in order:
        dth = (2 * rad[o] + gap) / R
        c = R * np.array([np.cos(theta + dth / 2), np.sin(theta + dth / 2)])
        centre[o], radius[o] = c, rad[o]
        rr = np.flatnonzero(org_r == o)
        mm_ = np.flatnonzero(org_m == o)
        idx_r = {int(j): k for k, j in enumerate(rr)}
        idx_m = {int(i): len(rr) + k for k, i in enumerate(mm_)}
        sel = np.isin(S.col, rr) & np.isin(S.row, mm_)
        e = np.c_[[idx_r[int(j)] for j in S.col[sel]], [idx_m[int(i)] for i in S.row[sel]]] if sel.any() else np.zeros((0, 2), int)
        xy = _layout(len(rr) + len(mm_), e, seed=len(o))
        pos_r[rr] = c + rad[o] * xy[:len(rr)]
        pos_m[mm_] = c + rad[o] * xy[len(rr):]
        theta += dth
    idx_r = {int(j): k for k, j in enumerate(hub_r)}
    idx_m = {int(i): len(hub_r) + k for k, i in enumerate(hub_m)}
    sel = np.isin(S.col, hub_r) & np.isin(S.row, hub_m)
    e = np.c_[[idx_r[int(j)] for j in S.col[sel]], [idx_m[int(i)] for i in S.row[sel]]] if sel.any() else np.zeros((0, 2), int)
    xy = _layout(len(hub_r) + len(hub_m), e, seed=7)
    pos_r[hub_r] = 0.8 * r_hub * xy[:len(hub_r)]
    pos_m[hub_m] = 0.8 * r_hub * xy[len(hub_r):]
    out = {"pos_r": pos_r, "pos_m": pos_m, "organs": np.array(order), "centres": np.array([centre[o] for o in order]),
           "radii": np.array([radius[o] for o in order]), "R": np.array(R), "r_hub": np.array(r_hub),
           "sizes": np.array([sizes[o] for o in order])}
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **out)
    return out


def render_edges(run: str | Path, wheel: dict, px: int, extent: tuple[float, float, float, float] | None = None,
                 highlight: np.ndarray | None = None) -> tuple[np.ndarray, tuple]:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    g = load_graph(str(run), "wholebody")
    S = sp.coo_matrix(g.S)
    pr, pm = wheel["pos_r"], wheel["pos_m"]
    org_r = np.array(g.organ_r)
    cat = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in org_r])[S.col]
    if highlight is not None:
        cat = np.where(np.isin(S.col, highlight), "Highlight", cat)
    df = pd.DataFrame({"x0": pm[S.row, 0], "y0": pm[S.row, 1], "x1": pr[S.col, 0], "y1": pr[S.col, 1],
                       "cat": pd.Categorical(cat)})
    if extent is None:
        R = float(wheel["R"]) + float(wheel["radii"].max()) * 1.05
        extent = (-R, R, -R, R)
    cvs = ds.Canvas(plot_width=px, plot_height=px, x_range=extent[:2], y_range=extent[2:])
    agg = cvs.line(df, x=["x0", "x1"], y=["y0", "y1"], axis=1, agg=ds.count_cat("cat"))
    key = {**SYSTEM_COLOR, "Hub": NEUTRAL, "Highlight": "#ec4647"}
    key = {k: v for k, v in key.items() if k in agg.coords["cat"].values}
    img = tf.set_background(tf.shade(agg, color_key=key, how="eq_hist", min_alpha=35), "white")
    rgba = img.to_numpy() if hasattr(img, "to_numpy") else np.asarray(img)
    arr = np.flipud(np.dstack([(rgba >> s) & 0xFF for s in (0, 8, 16, 24)]).astype(np.uint8))
    return arr, extent


def sparsity_image(S: sp.spmatrix, row_order: np.ndarray, col_order: np.ndarray, px_w: int) -> np.ndarray:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    C = sp.coo_matrix(S)
    rinv = np.empty_like(row_order)
    rinv[row_order] = np.arange(len(row_order))
    cinv = np.empty_like(col_order)
    cinv[col_order] = np.arange(len(col_order))
    m, n = S.shape
    px_h = max(50, int(px_w * m / n))
    df = pd.DataFrame({"x": cinv[C.col].astype(float), "y": (m - 1 - rinv[C.row]).astype(float),
                       "s": pd.Categorical(np.where(C.data < 0, "substrate", "product"))})
    cvs = ds.Canvas(plot_width=px_w, plot_height=px_h, x_range=(0, n), y_range=(0, m))
    agg = cvs.points(df, "x", "y", agg=ds.count_cat("s"))
    img = tf.set_background(tf.shade(agg, color_key={"substrate": "#257de0", "product": "#f47230"}, how="log", min_alpha=90), "white")
    img = tf.spread(img, px=0)
    rgba = img.to_numpy() if hasattr(img, "to_numpy") else np.asarray(img)
    return np.flipud(np.dstack([(rgba >> s) & 0xFF for s in (0, 8, 16, 24)]).astype(np.uint8))
