"""Images of the showcase run: dark canvas, every incidence and every node drawn (aggregated by datashader), a soft
bloom so dense regions glow. Only real data: the networks, the exact LP results and the trained network's own numbers.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

import quick_wbm as Q
from showcase import CACHE, FIG, RUN

BG = "#04050a"
INK, INK2 = "#eef1f7", "#8f98a8"
SYS = {"Nervous": "#4da3ff", "Digestive": "#ff8a3d", "Heart & blood": "#ff4d6d", "Immune": "#ffd23f",
       "Respiratory": "#2ee6a6", "Renal & urinary": "#b58cff", "Endocrine & reproductive": "#ff7ad9",
       "Muscle, skin & fat": "#8ee05a"}
HUB = "#d7dbe3"
FIRE = ["#04050a", "#2a0a3d", "#7a1466", "#d1305a", "#ff7a2f", "#ffd24a", "#fffbe0"]
ICE = ["#04050a", "#0b2545", "#135d9c", "#22a6d6", "#7fe9ff", "#f2feff"]
DIV = ["#19f0ff", "#0c6f8a", "#04050a", "#8a1456", "#ff3d9a"]


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------------------------------------------------------------- helpers

def _rgba(img) -> np.ndarray:
    a = img.to_numpy() if hasattr(img, "to_numpy") else np.asarray(img)
    return np.flipud(np.dstack([(a >> s) & 0xFF for s in (0, 8, 16, 24)]).astype(np.uint8))


def _on_bg(rgba: np.ndarray) -> np.ndarray:
    """RGBA over the dark background -> float RGB in 0..1."""
    from matplotlib.colors import to_rgb
    bg = np.array(to_rgb(BG))
    a = rgba[..., 3:4].astype(float) / 255
    return rgba[..., :3].astype(float) / 255 * a + bg * (1 - a)


def bloom(rgb: np.ndarray, sigmas=(3, 12), gains=(0.55, 0.45)) -> np.ndarray:
    """Add a blurred copy of what is brighter than the background, so the empty canvas stays exactly the background."""
    from matplotlib.colors import to_rgb
    from scipy.ndimage import gaussian_filter
    light = np.clip(rgb - np.array(to_rgb(BG)), 0, None)
    out = rgb.copy()
    for s, k in zip(sigmas, gains):
        out += k * np.dstack([gaussian_filter(light[..., c], s) for c in range(3)])
    return np.clip(out, 0, 1)


def legend_systems(fig, y: float = 0.022, size: float = 9.5) -> None:
    xs = np.cumsum([0] + [0.022 + 0.0068 * len(k) for k in SYS])[:-1]
    xs = 0.035 + xs * (0.93 / (xs[-1] + 0.022 + 0.0068 * len(list(SYS)[-1])))
    for x, (s_, c) in zip(xs, SYS.items()):
        fig.text(x, y, "●", color=c, fontsize=size * 1.35, va="center")
        fig.text(x + 0.013, y, s_, color=INK2, fontsize=size, va="center")


def blend_max(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.maximum(a, b)


_WB: dict = {}


def wb():
    if not _WB:
        from pku_poc.data import load_graph
        g = load_graph(str(RUN), "wholebody")
        _WB.update(g=g, S=sp.coo_matrix(g.S), wheel=dict(np.load(RUN / "figures_cache" / "organ_wheel.npz")))
        w = _WB["wheel"]
        r = float(w["R"]) + float(w["radii"].max()) * 1.06
        _WB["ext"] = (-r, r, -r, r)
    return _WB["g"], _WB["S"], _WB["wheel"], _WB["ext"]


def edge_frame(**cols):
    import pandas as pd
    g, S, w, _ = wb()
    pr, pm = w["pos_r"], w["pos_m"]
    return pd.DataFrame({"x0": pm[S.row, 0], "y0": pm[S.row, 1], "x1": pr[S.col, 0], "y1": pr[S.col, 1], **cols})


def raster_lines(df, px: int, agg, ext=None):
    import datashader as ds
    ext = ext or wb()[3]
    cvs = ds.Canvas(plot_width=px, plot_height=px, x_range=ext[:2], y_range=ext[2:])
    return cvs.line(df, x=["x0", "x1"], y=["y0", "y1"], axis=1, agg=agg)


def system_of_edges() -> np.ndarray:
    from pku_poc.figures.style import ORGAN_SYSTEM
    g, S, _, _ = wb()
    return np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in g.organ_r])[S.col]


def base_body(px: int) -> np.ndarray:
    """The whole network as a dim backdrop."""
    import datashader as ds
    import datashader.transfer_functions as tf
    agg = raster_lines(edge_frame(), px, ds.count())
    return _on_bg(_rgba(tf.shade(agg, cmap=["#0a0e19", "#232d45"], how="eq_hist", min_alpha=255)))


def value_layer(v_rxn: np.ndarray, px: int, cmap, lo: float = 0.02) -> np.ndarray:
    """Edges coloured by a 0..1 value of their reaction (the strongest edge wins in each pixel)."""
    import datashader as ds
    import datashader.transfer_functions as tf
    _, S, _, _ = wb()
    v = np.asarray(v_rxn, float)[S.col]
    keep = v > lo
    df = edge_frame(v=v)[keep]
    agg = raster_lines(df, px, ds.max("v"))
    return _on_bg(_rgba(tf.shade(agg, cmap=cmap, how="linear", span=(0.0, 1.0), min_alpha=255)))


def canvas(w: float, h: float):
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(w, h), facecolor=BG)
    return fig


def full_ax(fig, rect=(0, 0, 1, 1)):
    ax = fig.add_axes(rect)
    ax.set_facecolor(BG)
    ax.set_axis_off()
    return ax


def headline(fig, title: str, sub: str = "", x: float = 0.035, y: float = 0.965, size: float = 26) -> None:
    fig.text(x, y, title, color=INK, fontsize=size, fontweight="bold", ha="left", va="top")
    if sub:
        fig.text(x, y - size / 72 / fig.get_figheight() * 1.45, sub, color=INK2, fontsize=size * 0.46, ha="left", va="top",
                 linespacing=1.45)


def save(fig, name: str, dpi: int = 300) -> None:
    import matplotlib.pyplot as plt
    from PIL import Image
    FIG.mkdir(parents=True, exist_ok=True)
    (FIG / "preview").mkdir(exist_ok=True)
    p = FIG / f"{name}.png"
    fig.savefig(p, dpi=dpi, facecolor=BG)
    plt.close(fig)
    Image.MAX_IMAGE_PIXELS = None
    im = Image.open(p).convert("RGB")
    im.thumbnail((1500, 1500))
    im.save(FIG / "preview" / f"{name}.jpg", quality=88)
    log(f"wrote {p.name} ({Image.open(p).size[0]} x {Image.open(p).size[1]} px)")


def organ_labels(ax, size: float = 9) -> None:
    from pku_poc.figures.fig1 import ORGAN_LABEL
    _, _, w, _ = wb()
    for o, c, r in zip(w["organs"], w["centres"], w["radii"]):
        u = c / np.linalg.norm(c)
        p = c + u * (r * 1.13)
        ang = np.degrees(np.arctan2(u[1], u[0]))
        right = u[0] >= 0
        ax.text(*p, ORGAN_LABEL.get(str(o), str(o)), color=INK, fontsize=size, ha="left" if right else "right",
                va="center", rotation=ang if right else ang + 180, rotation_mode="anchor", alpha=0.92)


# ---------------------------------------------------------------- 01 the whole-body network

def whole_body(px: int = 5200) -> None:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    g, S, w, ext = wb()
    df = edge_frame(cat=pd.Categorical(system_of_edges()))
    agg = raster_lines(df, px, ds.count_cat("cat"))
    key = {k: v for k, v in {**SYS, "Hub": HUB}.items() if k in agg.coords["cat"].values}
    rgb = bloom(_on_bg(_rgba(tf.shade(agg, color_key=key, how="eq_hist", min_alpha=90))), (px / 1200, px / 260), (0.5, 0.42))
    fig = canvas(15, 15)
    ax = full_ax(fig, (0.06, 0.03, 0.88, 0.88))
    ax.imshow(rgb, extent=ext, interpolation="lanczos")
    lim = ext[1] * 1.13
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    organ_labels(ax, 10)
    ax.text(0, 0, "blood and\nbiofluids", color="#10131c", fontsize=11, ha="center", va="center", fontweight="bold")
    headline(fig, "One infant, one network",
             f"{g.n_mets:,} metabolites · {g.n_rxns:,} reactions · {g.S.nnz:,} stoichiometric links · {len(w['organs'])} organs "
             f"around a shared blood compartment.\nEvery link is drawn. Female infant whole-body model, day 1.", size=30)
    legend_systems(fig)
    save(fig, "01_whole_body_network", dpi=320)


# ---------------------------------------------------------------- 02 three matrices, one scale

def _matrix_rgb(kind: str, px_per_col: float) -> np.ndarray:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    from pku_poc.data import load_graph
    from pku_poc.figures.fig1 import _orders
    g = load_graph(str(RUN), kind)
    C = sp.coo_matrix(g.S)
    r, c = _orders(g, kind)
    rinv, cinv = np.empty_like(r), np.empty_like(c)
    rinv[r], cinv[c] = np.arange(len(r)), np.arange(len(c))
    m, n = g.S.shape
    pw, ph = max(40, int(n * px_per_col)), max(40, int(m * px_per_col))
    df = pd.DataFrame({"x": cinv[C.col].astype(float), "y": (m - 1 - rinv[C.row]).astype(float),
                       "s": pd.Categorical(np.where(C.data < 0, "substrate", "product"))})
    agg = ds.Canvas(plot_width=pw, plot_height=ph, x_range=(0, n), y_range=(0, m)).points(df, "x", "y", agg=ds.count_cat("s"))
    img = tf.spread(tf.shade(agg, color_key={"substrate": "#3aa0ff", "product": "#ff8a3d"}, how="eq_hist", min_alpha=220),
                    px=1)
    return bloom(_on_bg(_rgba(img)), (1.5, 7), (0.7, 0.6)), g


def matrices() -> None:
    scale = 5600 / 85662
    big, gw = _matrix_rgb("wholebody", scale)
    small = {k: _matrix_rgb(k, scale) for k in ("redhuman", "humangem")}
    W, H = 6000, 5250
    fig = canvas(W / 300, H / 300)
    ax = full_ax(fig)
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    x0, y0 = 200, 1090
    ax.imshow(big, extent=(x0, x0 + big.shape[1], y0 + big.shape[0], y0), interpolation="lanczos")
    dens = gw.S.nnz / (gw.n_mets * gw.n_rxns)
    ax.text(x0, y0 - 50, f"Infant whole body:  {gw.n_mets:,} metabolites × {gw.n_rxns:,} reactions,  {gw.S.nnz:,} coefficients. "
            f"{100 * (1 - dens):.3f} % of this matrix is empty.", color=INK, fontsize=15, va="bottom")
    names = {"redhuman": "Single cell (reduced Recon3)", "humangem": "Human-GEM"}
    xs = 4050
    for k in ("redhuman", "humangem"):
        img, g = small[k]
        ax.imshow(img, extent=(xs, xs + img.shape[1], 120 + img.shape[0], 120), interpolation="lanczos")
        ax.text(xs, 150 + img.shape[0], f"{names[k]}\n{g.n_mets:,} × {g.n_rxns:,}", color=INK2, fontsize=11, va="top",
                linespacing=1.4)
        xs += img.shape[1] + 330
    ax.text(4050, 95, "the same scale:", color=INK2, fontsize=11, va="bottom", style="italic")
    headline(fig, "Three maps of human metabolism, one scale",
             "Each dot is one stoichiometric coefficient: blue consumed, orange produced.\nOrgans form the blocks of the "
             "diagonal; blood and biofluids, the band below.", x=0.033, y=0.972, size=27)
    save(fig, "02_three_matrices_one_scale", dpi=300)


# ---------------------------------------------------------------- 03 a defect travels through the network

def wave(px: int = 1500) -> None:
    d = np.load(CACHE / "wave_pah.npz")
    wv, rx = d["wave"], d["rxns"]
    base = base_body(px)
    _, _, w, ext = wb()
    fig = canvas(20, 15.9)
    layers = list(range(1, 13))
    for k, li in enumerate(layers):
        u = np.clip(wv[li] / float(wv[li][rx].mean()), 0, 1) ** 1.25
        rgb = bloom(blend_max(base, value_layer(u, px, FIRE, lo=0.035)), (px / 700, px / 170), (0.45, 0.4))
        r, c = divmod(k, 4)
        ax = full_ax(fig, (0.02 + c * 0.243, 0.598 - r * 0.293, 0.232, 0.292))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        ax.text(ext[0] * 0.97, ext[3] * 0.93, f"layer {li}", color=INK, fontsize=15, fontweight="bold", va="top")
        if li == 1:
            ax.scatter(*w["pos_r"][rx].T, s=60, facecolors="none", edgecolors=INK, linewidths=0.7)
            ax.text(ext[0] * 0.97, ext[2] * 0.93, "rings: the closed PAH reactions (9 organs)", color=INK2, fontsize=9, va="bottom")
    headline(fig, "A single enzyme defect, travelling through a graph neural network",
             "Phenylalanine hydroxylase is closed in the nine organs that carry it (whole-body network, 146,106 nodes). Each panel is one "
             "message-passing layer: brightness is how far each reaction's\nstate has moved from the healthy body, beyond the "
             "shift all nodes share, as a share of the change at the closed reactions themselves. 12 layers · 64 channels · "
             "1,168,241 parameters.", size=25)
    save(fig, "03_defect_wave_through_the_network", dpi=300)


# ---------------------------------------------------------------- 04 every defect, a different body

def defects(px: int = 640, rows: int = 6, cols: int = 10) -> None:
    reach = np.load(CACHE / "reach.npy").astype(np.float32)
    genes = json.loads((CACHE / "reach_genes.json").read_text())
    g, _, _, ext = wb()
    org = np.array(g.organ_r)
    # variety first: the defects whose reach is most concentrated, one per leading organ where possible
    spec = reach / (np.median(reach, axis=0, keepdims=True) + 1e-3)          # against the typical defect, per reaction
    conc = np.quantile(spec, 0.999, axis=1)
    pick = list(np.argsort(-conc)[: rows * cols])
    base = base_body(px)
    fig = canvas(20, 13.4)
    for k, i in enumerate(pick):
        top = float(np.quantile(spec[i], 0.9995))
        u = np.clip((spec[i] - 1.15) / max(top - 1.15, 1e-6), 0, 1) ** 0.8
        rgb = bloom(blend_max(base, value_layer(u, px, FIRE, lo=0.04)), (px / 520, px / 140), (0.6, 0.6))
        r, c = divmod(k, cols)
        ax = full_ax(fig, (0.006 + c * 0.0988, 0.728 - r * 0.1445, 0.0975, 0.1425))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        ax.text(ext[0] * 0.96, ext[2] * 0.96, genes[i]["base"][0][:14], color=INK2, fontsize=6.5, va="bottom")
    headline(fig, f"{rows * cols} of 329 enzyme defects, each read by the network across the whole body",
             "One forward pass per defect: 0.19 s for 146,106 nodes on one consumer GPU, where the exact solver needs minutes "
             "per number.\nBrightness: where this defect moves the network's state more than the typical defect does. Labels: the "
             "closed reaction.", size=24)
    save(fig, "04_every_defect_a_different_body", dpi=300)


# ---------------------------------------------------------------- 05 the learned universe

def universe(px: int = 2400) -> None:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    from pku_poc.figures.style import ORGAN_SYSTEM
    xy = np.load(CACHE / "umap.npy")
    g, _, _, _ = wb()
    n_r = len(np.load(CACHE / "embed.npz")["hr"])
    org = list(g.organ_r[:n_r]) + list(g.organ_m)
    cat = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in org])
    lo, hi = np.quantile(xy, 0.03, axis=0), np.quantile(xy, 0.97, axis=0)
    pad = 0.04 * (hi - lo)
    df = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "cat": pd.Categorical(cat)})
    span = max(hi[0] - lo[0], hi[1] - lo[1]) / 2 * 1.08
    mid = (hi + lo) / 2
    cvs = ds.Canvas(plot_width=px, plot_height=px, x_range=(mid[0] - span, mid[0] + span), y_range=(mid[1] - span, mid[1] + span))
    agg = cvs.points(df, "x", "y", agg=ds.count_cat("cat"))
    key = {k: v for k, v in {**SYS, "Hub": HUB}.items() if k in agg.coords["cat"].values}
    img = tf.spread(tf.shade(agg, color_key=key, how="eq_hist", min_alpha=170), px=1, shape="circle")
    rgb = bloom(_on_bg(_rgba(img)), (px / 900, px / 200), (0.7, 0.6))
    fig = canvas(15, 15)
    ax = full_ax(fig, (0.04, 0.045, 0.92, 0.865))
    ax.imshow(rgb, interpolation="lanczos")
    headline(fig, "What the network knows: 146,098 points, one per molecule and reaction",
             "Each node of the whole body, placed by the 64 numbers the trained network holds for it (UMAP). Colour: organ "
             "system; pale: blood and biofluids.", size=24)
    legend_systems(fig)
    save(fig, "05_the_learned_universe", dpi=320)


# ---------------------------------------------------------------- 06 inside the network

def inside() -> None:
    import torch
    from matplotlib.colors import LinearSegmentedColormap
    from pku_poc.figures.fig1 import _orders
    from pku_poc.figures.style import ORGAN_SYSTEM
    cm = LinearSegmentedColormap.from_list("divdark", DIV)
    acts = np.load(CACHE / "acts_unperturbed.npy", mmap_mode="r")          # (13, n_rxn, 64)
    g, _, _, _ = wb()
    col = _orders(g, "wholebody")[1]
    nb, width = 3569, 24
    use = col[: nb * width]
    strips = []
    for li in range(acts.shape[0]):
        a = np.asarray(acts[li], np.float32)[use].reshape(nb, width, 64).mean(1).T      # (64, nb)
        strips.append(np.clip((a - a.mean()) / (a.std() + 1e-6), -2.6, 2.6))
    gap = np.full((10, nb), np.nan, np.float32)
    tap = np.vstack([x for s in strips for x in (s, gap)][:-1])
    sd = torch.load(RUN / "gpu" / "regimes" / "premid_s0" / "model.pt", map_location="cpu")["model"]
    parts = []
    for v in sd.values():
        x = v.float().flatten().numpy()
        parts.append((x - x.mean()) / (x.std() + 1e-9) if x.size > 1 else x * 0)
    wts = np.concatenate(parts)
    wcols = 2400
    pad = (-len(wts)) % wcols
    wimg = np.clip(np.r_[wts, np.full(pad, np.nan)].reshape(-1, wcols), -2.6, 2.6)
    fig = canvas(20, 14.6)
    ax = full_ax(fig, (0.05, 0.365, 0.935, 0.505))
    ax.imshow(tap, cmap=cm, aspect="auto", interpolation="nearest", vmin=-2.6, vmax=2.6)
    for li in range(13):
        ax.text(-18, li * 74 + 32, "input" if li == 0 else f"layer {li}", color=INK2, fontsize=9, ha="right", va="center")
    sysr = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in np.array(g.organ_r)[use]]).reshape(nb, width)[:, 0]
    ax2 = full_ax(fig, (0.05, 0.873, 0.935, 0.008))
    from matplotlib.colors import to_rgb
    ax2.imshow(np.array([[to_rgb({**SYS, "Hub": HUB}[s]) for s in sysr]]), aspect="auto", interpolation="nearest")
    ax3 = full_ax(fig, (0.05, 0.03, 0.935, 0.285))
    ax3.imshow(wimg, cmap=cm, aspect="auto", interpolation="nearest", vmin=-2.6, vmax=2.6)
    fig.text(0.05, 0.325, f"Every one of the network's {len(wts):,} learned parameters", color=INK, fontsize=14, va="bottom")
    headline(fig, "Inside the network: the whole body, as the model holds it",
             f"13 states × 64 channels × {g.n_rxns:,} reactions = {13 * 64 * g.n_rxns / 1e6:.0f} million numbers for one "
             "forward pass. Columns: reactions grouped by organ system (colour strip). Rows: channels.", size=25)
    save(fig, "06_inside_the_network", dpi=300)


# ---------------------------------------------------------------- 07 rivers of flux

def rivers(px: int = 5200) -> None:
    flux = Q.read_flux()
    g, _, w, ext = wb()
    names = {"phe_L[bc]": "phenylalanine", "tyr_L[bc]": "tyrosine", "orn[bc]": "ornithine"}
    x = np.abs(flux["phe_L[bc]"][: g.n_rxns])
    n_on = int((x > 1e-9).sum())
    u = np.clip((np.log10(np.maximum(x, 1e-12)) + 6) / 9, 0, 1)
    u[x <= 1e-9] = 0
    rgb = bloom(blend_max(base_body(px), value_layer(u, px, ICE, lo=0.02)), (px / 1200, px / 260), (0.5, 0.45))
    fig = canvas(15, 15)
    ax = full_ax(fig, (0.06, 0.03, 0.88, 0.88))
    ax.imshow(rgb, extent=ext, interpolation="lanczos")
    lim = ext[1] * 1.13
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    organ_labels(ax, 10)
    headline(fig, "One exact answer: rivers of flux through a whole body",
             f"The solver's optimum for the largest possible phenylalanine release into blood: {n_on:,} of {g.n_rxns:,} reactions "
             "carry flux.\nBrightness: flux on a logarithmic scale over nine orders of magnitude. One whole-body linear "
             "program of 169,595 constraints.", size=27)
    save(fig, "07_rivers_of_flux", dpi=320)


# ---------------------------------------------------------------- 08 the exact atlas

def atlas() -> None:
    from matplotlib.colors import LinearSegmentedColormap
    from pku_poc.data import load_atlas
    from scipy.cluster.hierarchy import leaves_list, linkage
    at = load_atlas(RUN)
    s = np.nan_to_num(at.E())
    ro = leaves_list(linkage(s, "ward"))
    co = leaves_list(linkage(s.T, "ward"))
    cm = LinearSegmentedColormap.from_list("divdark", DIV)
    fig = canvas(20, 12.2)
    ax = full_ax(fig, (0.03, 0.05, 0.94, 0.8))
    shown = np.sign(s) * np.abs(s) ** 0.45            # compressed scale, so the faint structure shows
    ax.imshow(shown[ro][:, co].T, cmap=cm, aspect="auto", interpolation="nearest", vmin=-0.95, vmax=0.95)
    fig.text(0.03, 0.03, "← 531 enzyme defects →", color=INK2, fontsize=11, va="center")
    fig.text(0.97, 0.03, "120 markers ↑   cyan: marker falls   magenta: marker rises   (compressed colour scale)", color=INK2,
             fontsize=11, va="center", ha="right")
    headline(fig, "An exact atlas of 531 enzyme defects",
             "Every cell is the exact, gene-specific shift of one secreted marker when one enzyme is lost (the part shared by all "
             "defects removed): 127,440 exact optima\nfrom 89,576 linear programs, no learning involved.", size=26)
    save(fig, "08_exact_atlas", dpi=300)


# ---------------------------------------------------------------- 09 the training swarm

def swarm() -> None:
    import matplotlib.patheffects as pe
    curves = []
    for p in sorted((RUN / "gpu").glob("*/*/record.json")):
        r = json.loads(p.read_text())
        h = r.get("history") or []
        if h and p.parent.parent.name != "humangem":
            curves.append((p.parent.parent.name, [x["step"] for x in h], [x.get("residual_skill", np.nan) for x in h]))
    try:
        import optuna
        optuna.logging.set_verbosity(optuna.logging.ERROR)
        for d in ("d1", "d2"):
            st = f"sqlite:///{RUN / 'gpu' / d / 'optuna.db'}"
            for summ in optuna.get_all_study_summaries(st):
                for t in optuna.load_study(study_name=summ.study_name, storage=st).trials:
                    iv = t.intermediate_values
                    if len(iv) > 1:
                        ks = sorted(iv)
                        curves.append((d, [k for k in ks], [iv[k] for k in ks]))
    except Exception as e:  # noqa: BLE001
        log(f"optuna trials not read: {e!r}")
    col = {"regimes": "#19f0ff", "controls": "#ff3d9a", "d1": "#ffd23f", "d2": "#8ee05a", "labeling": "#b58cff",
           "posttrain": "#ff8a3d", "humangem": "#4da3ff", "interpret": "#d7dbe3"}
    lab = {"regimes": "training regimes", "controls": "wiring controls", "d1": "architecture search", "d2": "fine-tuning search",
           "labeling": "distance labelling", "posttrain": "post-training", "humangem": "Human-GEM transfer",
           "interpret": "self-explaining model"}
    fig = canvas(20, 10.5)
    ax = fig.add_axes((0.06, 0.1, 0.9, 0.7))
    ax.set_facecolor(BG)
    seen = set()
    for stage, xs, ys in curves:
        c = col.get(stage, "#d7dbe3")
        xs = np.asarray(xs, float)
        xs = xs / xs.max()
        ax.plot(xs, ys, color=c, lw=7, alpha=0.05, solid_capstyle="round")
        ax.plot(xs, ys, color=c, lw=3.2, alpha=0.12, solid_capstyle="round")
        ax.plot(xs, ys, color=c, lw=1.1, alpha=0.9, label=lab.get(stage, stage) if stage not in seen else None)
        seen.add(stage)
    ax.set_ylim(-0.09, 0.2)
    ax.axhline(0, color=INK2, lw=0.6, alpha=0.6)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.tick_params(colors=INK2, labelsize=11, length=0)
    ax.set_xlabel("progress through each run", color=INK2, fontsize=12)
    ax.set_ylabel("skill on unseen defects (validation)", color=INK2, fontsize=12)
    ax.legend(frameon=False, labelcolor=INK, fontsize=11, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    headline(fig, f"{len(curves)} learning curves of a graph network on human metabolism",
             "Every learning curve of the programme: six network families, three training regimes, searches and controls. "
             "5.2 GPU-hours on one consumer card.", size=26)
    save(fig, "09_training_swarm", dpi=300)


# ---------------------------------------------------------------- poster

def poster() -> None:
    from PIL import Image, ImageDraw, ImageFont
    Image.MAX_IMAGE_PIXELS = None
    tiles = ["01_whole_body_network", "03_defect_wave_through_the_network", "05_the_learned_universe",
             "07_rivers_of_flux", "06_inside_the_network", "02_three_matrices_one_scale",
             "04_every_defect_a_different_body", "08_exact_atlas", "09_training_swarm"]
    tiles = [t for t in tiles if (FIG / f"{t}.png").exists()]
    Wd, gap, top = 9000, 60, 620
    cols = [[tiles[i] for i in idx if i < len(tiles)] for idx in ((0, 3, 8), (1, 4, 6), (2, 5, 7))]
    cw = (Wd - 4 * gap) // 3
    ims = {t: Image.open(FIG / f"{t}.png").convert("RGB") for t in tiles}
    hs = [sum(int(ims[t].size[1] * cw / ims[t].size[0]) + gap for t in c) for c in cols]
    Ht = top + max(hs) + gap
    out = Image.new("RGB", (Wd, Ht), BG)
    for ci, c in enumerate(cols):
        y = top
        for t in c:
            im = ims[t].resize((cw, int(ims[t].size[1] * cw / ims[t].size[0])), Image.LANCZOS)
            out.paste(im, (gap + ci * (cw + gap), y))
            y += im.size[1] + gap
    dr = ImageDraw.Draw(out)
    try:
        f1 = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", 230)
        f2 = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf", 92)
    except OSError:
        f1 = f2 = ImageFont.load_default()
    dr.text((gap * 2, 110), "Human metabolism, read by a graph neural network", fill=INK, font=f1)
    dr.text((gap * 2, 400), "146,098 nodes · 296,797 links · 30 organs · 256,007 exact linear programs · 1,168,241 learned "
            "parameters · every image drawn from the models and runs themselves", fill=INK2, font=f2)
    out.save(FIG / "00_poster.png")
    pv = out.copy()
    pv.thumbnail((1700, 1700))
    pv.save(FIG / "preview" / "00_poster.jpg", quality=88)
    log(f"wrote 00_poster.png ({Wd} x {Ht} px)")


# ---------------------------------------------------------------- art for the book (no baked headlines)

BOOK_IMAGES = Path("/home/alejandro/Documents/book-factory/books/metabolism-read-by-a-graph-network/images")


def _jpg(rgb: np.ndarray, name: str, max_w: int | None = None, quality: int = 90) -> None:
    from PIL import Image
    BOOK_IMAGES.mkdir(parents=True, exist_ok=True)
    im = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    if max_w and im.size[0] > max_w:
        im = im.resize((max_w, round(im.size[1] * max_w / im.size[0])), Image.LANCZOS)
    im.save(BOOK_IMAGES / name, quality=quality, optimize=True)
    log(f"book image {name}: {im.size[0]} x {im.size[1]} px, {(BOOK_IMAGES / name).stat().st_size // 1024} KB")


def _fig_jpg(fig, name: str, dpi: int = 300, quality: int = 90) -> None:
    import io
    import matplotlib.pyplot as plt
    from PIL import Image
    BOOK_IMAGES.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    fig.savefig(buf, dpi=dpi, facecolor=BG, format="png")
    plt.close(fig)
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    im.save(BOOK_IMAGES / name, quality=quality, optimize=True)
    log(f"book image {name}: {im.size[0]} x {im.size[1]} px, {(BOOK_IMAGES / name).stat().st_size // 1024} KB")


def _wheel_rgb(px: int) -> np.ndarray:
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    agg = raster_lines(edge_frame(cat=pd.Categorical(system_of_edges())), px, ds.count_cat("cat"))
    key = {k: v for k, v in {**SYS, "Hub": HUB}.items() if k in agg.coords["cat"].values}
    return bloom(_on_bg(_rgba(tf.shade(agg, color_key=key, how="eq_hist", min_alpha=90))), (px / 1200, px / 260), (0.5, 0.42))


def _rivers_rgb(px: int) -> tuple[np.ndarray, int]:
    g = wb()[0]
    x = np.abs(Q.read_flux()["phe_L[bc]"][: g.n_rxns])
    u = np.clip((np.log10(np.maximum(x, 1e-12)) + 6) / 9, 0, 1)
    u[x <= 1e-9] = 0
    return bloom(blend_max(base_body(px), value_layer(u, px, ICE, lo=0.02)), (px / 1200, px / 260), (0.5, 0.45)), int((x > 1e-9).sum())


def _labelled(rgb: np.ndarray, name: str, size: float = 13) -> None:
    _, _, _, ext = wb()
    fig = canvas(8, 8)
    ax = full_ax(fig)
    ax.imshow(rgb, extent=ext, interpolation="lanczos")
    lim = ext[1] * 1.24
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    organ_labels(ax, size)
    _fig_jpg(fig, name)


def book_art() -> None:
    from matplotlib.colors import LinearSegmentedColormap, to_rgb
    from PIL import Image
    g, _, w, ext = wb()
    bg = np.array(to_rgb(BG))
    # 1. the whole-body network: labelled square, plain square, and a 5:3 canvas with the wheel on the right
    wheel = _wheel_rgb(2400)
    _labelled(wheel, "wheel.jpg")
    _jpg(wheel, "wheel-plain.jpg")
    big = _wheel_rgb(2600)
    wide = np.tile(bg, (1800, 3000, 1))
    y0, x0 = -400, 1050                                    # the wheel overflows the page on three sides
    ys, xs = slice(max(0, y0), min(1800, y0 + 2600)), slice(x0, min(3000, x0 + 2600))
    wide[ys, xs] = big[ys.start - y0: ys.stop - y0, : xs.stop - x0]
    fade = np.clip((np.arange(3000) - 1050) / 500, 0, 1)[None, :, None]          # soft left edge, so text can sit there
    _jpg(wide * fade + bg * (1 - fade), "wheel-wide.jpg")
    # 2. exact flux
    riv, n_on = _rivers_rgb(2400)
    _labelled(riv, "rivers.jpg")
    # 3. the three matrices: the whole body, and the two small ones rendered sharper (shown at the same scale in the book)
    mb, gb = _matrix_rgb("wholebody", 3000 / 85662)
    _jpg(mb, "matrix-body.jpg")
    for kind, nm in (("redhuman", "matrix-cell.jpg"), ("humangem", "matrix-gem.jpg")):
        mk, _ = _matrix_rgb(kind, 4 * 3000 / 85662)
        _jpg(mk, nm)
    # 4. the defect through the layers: 6 x 2
    d = np.load(CACHE / "wave_pah.npz")
    wv, rx = d["wave"], d["rxns"]
    px = 700
    base = base_body(px)
    fig = canvas(14, 14 * 2 / 6)
    for k, li in enumerate(range(1, 13)):
        u = np.clip(wv[li] / float(wv[li][rx].mean()), 0, 1) ** 1.25
        rgb = bloom(blend_max(base, value_layer(u, px, FIRE, lo=0.035)), (px / 700, px / 170), (0.45, 0.4))
        r, c = divmod(k, 6)
        ax = full_ax(fig, (c / 6, 0.5 - r * 0.5, 1 / 6, 0.5))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        ax.text(ext[0] * 0.95, ext[3] * 0.93, f"{li}", color=INK, fontsize=15, fontweight="bold", va="top")
    _fig_jpg(fig, "wave.jpg")
    # 5. thirty defects: 10 x 3
    reach = np.load(CACHE / "reach.npy").astype(np.float32)
    spec = reach / (np.median(reach, axis=0, keepdims=True) + 1e-3)
    pick = np.argsort(-np.quantile(spec, 0.999, axis=1))[:30]
    px = 420
    base = base_body(px)
    tiles = []
    for i in pick:
        top = float(np.quantile(spec[i], 0.9995))
        u = np.clip((spec[i] - 1.15) / max(top - 1.15, 1e-6), 0, 1) ** 0.8
        tiles.append(bloom(blend_max(base, value_layer(u, px, FIRE, lo=0.04)), (px / 520, px / 140), (0.6, 0.6)))
    _jpg(np.vstack([np.hstack(tiles[r * 10:(r + 1) * 10]) for r in range(3)]), "defects.jpg")
    # 6. the learned map: square and 5:3
    import datashader as ds
    import datashader.transfer_functions as tf
    import pandas as pd
    from pku_poc.figures.style import ORGAN_SYSTEM
    xy = np.load(CACHE / "umap.npy")
    n_r = len(np.load(CACHE / "embed.npz")["hr"])
    cat = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in list(g.organ_r[:n_r]) + list(g.organ_m)])
    df = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "cat": pd.Categorical(cat)})
    lo, hi = np.quantile(xy, 0.03, axis=0), np.quantile(xy, 0.97, axis=0)
    mid, half = (hi + lo) / 2, max(hi[0] - lo[0], hi[1] - lo[1]) / 2 * 1.08
    for name, (pw, ph), fx in (("universe.jpg", (2400, 2400), 1.0), ("universe-wide.jpg", (3000, 1800), 5 / 3)):
        cvs = ds.Canvas(plot_width=pw, plot_height=ph, x_range=(mid[0] - half * fx, mid[0] + half * fx),
                        y_range=(mid[1] - half, mid[1] + half))
        agg = cvs.points(df, "x", "y", agg=ds.count_cat("cat"))
        key = {k: v for k, v in {**SYS, "Hub": HUB}.items() if k in agg.coords["cat"].values}
        img = tf.spread(tf.shade(agg, color_key=key, how="eq_hist", min_alpha=170), px=1, shape="circle")
        _jpg(bloom(_on_bg(_rgba(img)), (ph / 900, ph / 200), (0.7, 0.6)), name)
    # 7. inside the network: the activation tapestry with its organ strip, and the weights
    from pku_poc.figures.fig1 import _orders
    cm = LinearSegmentedColormap.from_list("divdark", DIV)
    acts = np.load(CACHE / "acts_unperturbed.npy", mmap_mode="r")
    col = _orders(g, "wholebody")[1]
    nb, width = 3569, 24
    use = col[: nb * width]
    strips = []
    for li in range(acts.shape[0]):
        a = np.asarray(acts[li], np.float32)[use].reshape(nb, width, 64).mean(1).T
        strips.append(np.clip((a - a.mean()) / (a.std() + 1e-6), -2.6, 2.6))
    gap = np.full((10, nb), np.nan, np.float32)
    tap = np.vstack([x for s_ in strips for x in (s_, gap)][:-1])
    sysr = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in np.array(g.organ_r)[use]]).reshape(nb, width)[:, 0]
    fig = canvas(13, 6.6)
    ax2 = full_ax(fig, (0.075, 0.965, 0.92, 0.022))
    ax2.imshow(np.array([[to_rgb({**SYS, "Hub": HUB}[s_]) for s_ in sysr]]), aspect="auto", interpolation="nearest")
    ax = full_ax(fig, (0.075, 0.01, 0.92, 0.945))
    ax.imshow(tap, cmap=cm, aspect="auto", interpolation="nearest", vmin=-2.6, vmax=2.6)
    for li in range(13):
        fig.text(0.068, 0.955 - (li * 74 + 32) / tap.shape[0] * 0.945, "input" if li == 0 else f"layer {li}", color=INK2,
                 fontsize=10.5, ha="right", va="center")
    _fig_jpg(fig, "inside.jpg")
    import torch
    sd = torch.load(RUN / "gpu" / "regimes" / "premid_s0" / "model.pt", map_location="cpu")["model"]
    parts = []
    for v in sd.values():
        x = v.float().flatten().numpy()
        parts.append((x - x.mean()) / (x.std() + 1e-9) if x.size > 1 else x * 0)
    wts = np.concatenate(parts)
    wcols = 2400
    wimg = np.clip(np.r_[wts, np.full((-len(wts)) % wcols, np.nan)].reshape(-1, wcols), -2.6, 2.6)
    _jpg(cm(np.nan_to_num((wimg + 2.6) / 5.2, nan=0.5))[..., :3], "weights.jpg")
    # 8. the exact atlas
    from pku_poc.data import load_atlas
    from scipy.cluster.hierarchy import leaves_list, linkage
    at = load_atlas(RUN)
    s = np.nan_to_num(at.E())
    ro, co = leaves_list(linkage(s, "ward")), leaves_list(linkage(s.T, "ward"))
    shown = (np.sign(s) * np.abs(s) ** 0.45)[ro][:, co].T
    big_ = np.kron(cm(np.clip((shown + 0.95) / 1.9, 0, 1))[..., :3], np.ones((9, 5, 1)))
    _jpg(big_, "atlas.jpg")
    (BOOK_IMAGES / "facts.json").write_text(json.dumps(dict(
        rivers_reactions_with_flux=n_on, nodes=int(g.n_mets + g.n_rxns), mets=int(g.n_mets), rxns=int(g.n_rxns),
        links=int(g.S.nnz), organs=int(len(w["organs"])), weights=int(len(wts)),
        matrix_px={"body": [3000, round(3000 * g.n_mets / g.n_rxns)]}), indent=1))


ALL = {"whole_body": whole_body, "matrices": matrices, "wave": wave, "defects": defects, "universe": universe,
       "inside": inside, "rivers": rivers, "atlas": atlas, "swarm": swarm, "poster": poster}
EXTRA = {"book": book_art}


def main(names: list[str]) -> None:
    for n in names or list(ALL):
        t = time.time()
        {**ALL, **EXTRA}[n]()
        log(f"{n}: {time.time() - t:.0f}s")
