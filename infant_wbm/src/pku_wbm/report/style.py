"""One look for every figure: white surface, text inks, a fixed categorical order, thin marks, recessive grid.

The categorical order is the validated default of the charting guide used for this project (adjacent slots stay
apart under colour-vision deficiency); the first three also separate when every pair is compared. Text never takes
a series colour.
"""

from __future__ import annotations

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e4e4e4"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
NEUTRAL = "#9c9c9c"   # reference marks (targets, ranges, the authors' values)


def apply() -> None:
    import matplotlib as mpl

    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "figure.dpi": 110, "savefig.dpi": 160, "savefig.bbox": "tight",
        "font.size": 9.5, "font.family": "DejaVu Sans",
        "text.color": TEXT, "axes.labelcolor": TEXT_SECONDARY, "axes.titlecolor": TEXT,
        "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 8,
        "axes.labelsize": 9, "xtick.color": TEXT_SECONDARY, "ytick.color": TEXT_SECONDARY,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.edgecolor": GRID, "axes.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "xtick.major.size": 0, "ytick.major.size": 0,
        "lines.linewidth": 2.0, "lines.markersize": 6.5,
        "legend.frameon": False, "legend.fontsize": 8.5,
        "axes.prop_cycle": mpl.cycler(color=SERIES),
    })


__all__ = ["apply", "SERIES", "NEUTRAL", "TEXT", "TEXT_SECONDARY", "GRID", "SURFACE"]
