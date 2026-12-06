"""Journal figure standards: sizes, type, colour, panel files and provenance.

Every panel is written as vector PDF and SVG (text kept as text) plus 600-dpi TIFF (LZW) and PNG, with a JSON
sidecar naming its inputs and their hashes. Assembled figures are PDF + TIFF. Liberation Sans stands in for Arial
(identical metrics; Arial is not installed here). Colour rules follow the charting guide: at most 8 categorical
hues in a fixed order, single-hue sequential maps, two-hue diverging maps with a neutral grey midpoint, text in
text inks only.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path
from typing import Any, Iterable

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from pku_wbm.report.style import GRID, NEUTRAL, SERIES, SURFACE, TEXT, TEXT_SECONDARY

JOURNALS = {"nature": {"single": 89, "double": 183, "max_h": 247},
            "cell": {"single": 85, "double": 174, "max_h": 225},
            "science": {"single": 57, "double": 121, "max_h": 230}}
FONT = "Liberation Sans"
DIVERGING = LinearSegmentedColormap.from_list("div", ["#1f5aa8", "#7fb0ea", "#eeeeee", "#f6ad7f", "#bf4d12"])
SEQUENTIAL = LinearSegmentedColormap.from_list("seq", ["#f2f7fd", "#9cc4f2", "#257de0", "#123f78"])
ORGAN_SYSTEMS = {
    "Nervous": ["Brain", "Scord", "Retina"],
    "Digestive": ["Liver", "Gall", "Pancreas", "Stomach", "Colon", "sIEC"],
    "Heart & blood": ["Heart", "RBC", "Platelet"],
    "Immune": ["Bcells", "CD4Tcells", "Nkcells", "Monocyte", "Spleen"],
    "Respiratory": ["Lung"],
    "Renal & urinary": ["Kidney", "Urinarybladder"],
    "Endocrine & reproductive": ["Thyroidgland", "Pthyroidgland", "Agland", "Breast", "Ovary", "Uterus", "Cervix", "Testis", "Prostate"],
    "Muscle, skin & fat": ["Muscle", "Skin", "Adipocytes"],
}
SYSTEM_COLOR = dict(zip(ORGAN_SYSTEMS, SERIES))
ORGAN_SYSTEM = {o: s for s, organs in ORGAN_SYSTEMS.items() for o in organs}


def mm(x: float) -> float:
    return x / 25.4


def setup(journal: str = "nature") -> dict:
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [FONT, "Nimbus Sans", "DejaVu Sans"], "font.size": 6,
        "axes.labelsize": 6, "axes.titlesize": 6.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "legend.fontsize": 5.5, "legend.frameon": False,
        "axes.linewidth": 0.4, "xtick.major.width": 0.4, "ytick.major.width": 0.4, "xtick.major.size": 2,
        "ytick.major.size": 2, "lines.linewidth": 0.9, "lines.markersize": 3, "patch.linewidth": 0.4,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "axes.edgecolor": "#8a8a8a",
        "text.color": TEXT, "axes.labelcolor": TEXT, "xtick.color": TEXT_SECONDARY, "ytick.color": TEXT_SECONDARY,
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 600,
        "axes.prop_cycle": mpl.cycler(color=SERIES), "image.interpolation": "nearest",
    })
    return JOURNALS[journal]


def _hash(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def save(fig, out_dir: Path, name: str, inputs: Iterable[str | Path] = (), note: str = "", assembled: bool = False) -> list[Path]:
    """Write a panel (or an assembled figure) in every format, plus its provenance sidecar."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    exts = ("pdf", "tiff") if assembled else ("pdf", "svg", "tiff", "png")
    for ext in exts:
        p = out_dir / f"{name}.{ext}"
        kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(p, dpi=600, bbox_inches="tight", pad_inches=0.02, **kw)
        paths.append(p)
    side = {"name": name, "written": time.strftime("%Y-%m-%d %H:%M:%S"), "note": note,
            "inputs": {str(i): _hash(Path(i)) for i in inputs if Path(i).exists()},
            "size_mm": [round(fig.get_figwidth() * 25.4, 1), round(fig.get_figheight() * 25.4, 1)]}
    (out_dir / f"{name}.json").write_text(json.dumps(side, indent=1))
    plt.close(fig)
    return paths


def letter(ax, s: str, x: float = -0.08, y: float = 1.04) -> None:
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left", color=TEXT)


def place_letters(fig, pairs, gap_pt: float = 3.0, size: float = 8) -> None:
    """Panel letters placed after layout: left of everything the panel draws (tick labels, axis labels, legends)
    and never over its title, which starts at the axes' left edge. Top aligned with the panel's top."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    px = fig.dpi / 72.0
    from matplotlib.transforms import Bbox
    for ax, s in pairs:
        axs = list(ax) if isinstance(ax, (list, tuple)) else [ax]       # a panel may span several axes
        bb = Bbox.union([a.get_tightbbox(r) for a in axs])
        x_axes = min(a.get_window_extent(r).x0 for a in axs)
        x = min(bb.x0, x_axes - (size * 0.75 + gap_pt) * px)
        fx, fy = inv.transform((x, bb.y1))
        fig.text(fx, fy, s, fontsize=size, fontweight="bold", ha="left", va="top", color=TEXT)


def repel(ax, texts, anchors=None, iters: int = 400, pad_px: float = 1.5, leader: bool = True,
          leader_min_px: float = 6.0, lw: float = 0.3, color: str = "#9a9a9a", obstacles=None) -> None:
    """Move text labels apart until their boxes no longer overlap (axis-aligned box separation, display space);
    labels that end up away from their anchor get a thin leader line. anchors: data coordinates per label
    (default: the label's starting position). obstacles: (N, 2) data points labels should not sit on."""
    import numpy as np
    fig = ax.figure
    ax.set_xlim(ax.get_xlim())                     # freeze the view: leaders must not rescale the axes afterwards
    ax.set_ylim(ax.get_ylim())
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    tr, inv = ax.transData, ax.transData.inverted()
    pos = np.array([tr.transform(t.get_position()) for t in texts], float)
    anc = np.array([tr.transform(a) for a in anchors], float) if anchors is not None else pos.copy()
    obs = tr.transform(np.asarray(obstacles, float)) if obstacles is not None and len(obstacles) else np.zeros((0, 2))
    for _ in range(iters):
        B = np.array([[b.x0 - pad_px, b.y0 - pad_px, b.x1 + pad_px, b.y1 + pad_px]
                      for b in (t.get_window_extent(r) for t in texts)])
        disp = np.zeros_like(pos)
        hit = False
        for i in range(len(texts)):
            for j in range(i + 1, len(texts)):
                ox = min(B[i, 2], B[j, 2]) - max(B[i, 0], B[j, 0])
                oy = min(B[i, 3], B[j, 3]) - max(B[i, 1], B[j, 1])
                if ox > 0 and oy > 0:
                    hit = True
                    if oy <= ox:
                        sg = 1.0 if B[i, 1] + B[i, 3] >= B[j, 1] + B[j, 3] else -1.0
                        disp[i, 1] += sg * (oy / 2 + 0.5); disp[j, 1] -= sg * (oy / 2 + 0.5)
                    else:
                        sg = 1.0 if B[i, 0] + B[i, 2] >= B[j, 0] + B[j, 2] else -1.0
                        disp[i, 0] += sg * (ox / 2 + 0.5); disp[j, 0] -= sg * (ox / 2 + 0.5)
            for p in obs:
                if B[i, 0] < p[0] < B[i, 2] and B[i, 1] < p[1] < B[i, 3] and np.hypot(*(p - anc[i])) > 1.0:
                    hit = True
                    cy = (B[i, 1] + B[i, 3]) / 2
                    disp[i, 1] += (B[i, 3] - p[1] + 0.5) if cy >= p[1] else -(p[1] - B[i, 1] + 0.5)
        if not hit:
            break
        pos += 0.6 * disp
        for t, p in zip(texts, pos):
            t.set_position(inv.transform(p))
    if leader:
        for t, a in zip(texts, anc):
            b = t.get_window_extent(r)
            qx, qy = min(max(a[0], b.x0), b.x1), min(max(a[1], b.y0), b.y1)
            if np.hypot(qx - a[0], qy - a[1]) > leader_min_px:
                p0, p1 = inv.transform(a), inv.transform((qx, qy))
                ax.plot([p0[0], p1[0]], [p0[1], p1[1]], lw=lw, color=color, zorder=t.get_zorder() - 0.5, clip_on=False,
                        scalex=False, scaley=False)


def spread_1d(y, min_gap: float, lo: float | None = None, hi: float | None = None):
    """Positions as close as possible to y (any order) with at least min_gap between neighbours (and within
    [lo, hi] when given): for stacked labels along one axis."""
    import numpy as np
    y = np.asarray(y, float)
    o = np.argsort(y)
    v = y[o].copy()
    for _ in range(200):
        moved = False
        for k in range(1, len(v)):
            if v[k] - v[k - 1] < min_gap - 1e-12:
                mid = (v[k] + v[k - 1]) / 2
                v[k - 1], v[k] = mid - min_gap / 2, mid + min_gap / 2
                moved = True
        if lo is not None and v[0] < lo:
            v += lo - v[0]; moved = True
        if hi is not None and v[-1] > hi:
            v -= v[-1] - hi; moved = True
        if not moved:
            break
    out = np.empty_like(v)
    out[o] = v
    return out


def legend_handles(items: list[tuple[str, str]], marker: str = "o", size: float = 4):
    from matplotlib.lines import Line2D
    return [Line2D([], [], marker=marker, linestyle="", markersize=size, markerfacecolor=c, markeredgecolor="none", label=l)
            for l, c in items]


__all__ = ["setup", "save", "letter", "place_letters", "repel", "spread_1d", "mm", "SERIES", "NEUTRAL", "TEXT",
           "TEXT_SECONDARY", "GRID", "DIVERGING", "SEQUENTIAL", "ORGAN_SYSTEMS", "SYSTEM_COLOR", "ORGAN_SYSTEM",
           "legend_handles"]
