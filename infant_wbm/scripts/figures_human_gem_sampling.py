"""Figures of the Human-GEM sampling report, drawn only from saved tables and runs.

    .venv/bin/python scripts/figures_human_gem_sampling.py --version v1     # docs/figures/human_gem_sampling_*.png, outside git

Run scripts/analyse_human_gem_sampling.py first.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyse_human_gem_sampling import CURRENT, people, save, summary  # noqa: E402
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.campaign import PLAN  # noqa: E402
from pku_wbm.paths import PROJECT_ROOT  # noqa: E402

BLUE, ORANGE = "#257de0", "#f47230"  # healthy, PKU
INK, INK2, GRID, REST, SURFACE = "#191919", "#666666", "#e4e4e4", "#b8b8b8", "#ffffff"
NAMES = dict(average="Average person", people="Virtual people", hepg2="HepG2 cell", sensitivity="Sensitivity", prediction="One flux left out")
FIGURES = PROJECT_ROOT / "docs" / "figures"
PANELS = [  # reactions whose absolute fluxes are added, title, where the difference comes from
    (("MAR08539",), "Phe → Tyr (PAH)", "input"), (("MAR06725",), "Phe transamination", "input"), (("MAR09064",), "Tyr uptake", "input"), (("MAR09043",), "Phe uptake", "input when healthy"),
    (("MAR03925", "MAR04523"), "BH4 recycling", "equals PAH"), (("MAR06772",), "Tyr breakdown", "from Tyr uptake and PAH"), (("MAR11438", "MAR10440"), "Both Phe acids, output", "from transamination"),
    (("MAR06916",), "ATP synthase", "result")]


PLAIN = {"MAR09960": "Phenyllactate leaves the cell", "MAR10440": "Phenyllactate leaves the cell", "MAR11442": "Phenylpyruvate leaves the cell", "MAR05074": "Tyrosine enters the cell",
         "MAR05099": "Tyrosine enters the mitochondrion", "MAR06781": "4-Hydroxyphenylpyruvate transport", "MAR06772": "4-Hydroxyphenylpyruvate dioxygenase (HPD)",
         "MAR06768": "Tyrosine transaminase", "MAR06780": "Tyrosine transaminase, 2-oxoglutarate", "MAR06774": "Homogentisate dioxygenase", "MAR04523": "Dihydropteridine reductase, NADPH", "MAR03925": "Dihydropteridine reductase, NADH",
         "MAR08538": "Pterin-4a-carbinolamine dehydratase", "MAR02299": "Tyrosine to the mitochondrion, vesicular"}


def style() -> None:
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8,
                         "axes.edgecolor": REST, "axes.linewidth": .8, "axes.labelcolor": INK2, "axes.titlesize": 8.5, "axes.titlecolor": INK,
                         "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8,
                         "axes.axisbelow": True, "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE, "legend.frameon": False})


def keep(fig: plt.Figure, name: str) -> Path:
    FIGURES.mkdir(parents=True, exist_ok=True)
    path = FIGURES / f"human_gem_sampling_{name}.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def phe_block(version: str) -> Path:
    """Mean flux of every virtual person, healthy and with PKU, joined by a line."""
    who = people(version)
    add = lambda run, reactions: 1000 * summary(version, run)["mean"].reindex(list(reactions)).abs().sum()
    value = {c: np.array([[add(f"{p}_{c}_s1", r) for r, *_ in PANELS] for p in who]) for c in ("healthy", "pku")}
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.4), layout="constrained")
    for k, ((_, title, note), ax) in enumerate(zip(PANELS, axes.flat)):
        h, p = value["healthy"][:, k], value["pku"][:, k]
        ax.plot([0, 1], [h, p], color=REST, lw=.9, zorder=1)
        for x, y, colour in ((0, h, BLUE), (1, p, ORANGE)):
            ax.scatter(np.full(len(y), x), y, s=34, color=colour, edgecolor=SURFACE, linewidth=1, zorder=2, clip_on=False)
        ax.set_title(f"{title}\n", loc="left", pad=2)
        ax.text(0, 1.02, note, transform=ax.transAxes, color=INK2, fontsize=7.5, va="bottom")
        ax.set(xlim=(-.35, 1.35), xticks=[0, 1], xticklabels=["Healthy", "PKU"], ylim=(0, max(h.max(), p.max()) * 1.08))
        ax.grid(axis="x", visible=False)
        ax.locator_params(axis="y", nbins=4)
    fig.supylabel("Mean flux, µmol per gram of dry liver and hour", fontsize=8, color=INK2)
    return keep(fig, "phe_block")


def effects(version: str, table: pd.DataFrame, bounds_differ: set[str], top: int = 24, least: float = 1.1) -> Path:
    """Reactions with the same bounds in both conditions whose flux changes by 10 % or more and in the same direction in everybody: ratio per person."""
    who = people(version)
    t = table[~table["id"].isin(bounds_differ) & (table[["people_up", "people_down"]].max(axis=1) == len(who)) & table["ratio"].gt(0) & (table["healthy"].abs() > 1e-5)]
    h, p = (np.stack([summary(version, f"{q}_{c}_s1")["mean"].reindex(t["id"]).to_numpy() for q in who]) for c in ("healthy", "pku"))
    ratio = np.divide(p, h, out=np.full(p.shape, np.nan), where=np.abs(h) > 1e-9)
    middle = np.median(ratio, 0)
    keep_these = (ratio > 0).all(0) & (np.maximum(middle, 1 / np.where(middle > 0, middle, np.nan)) >= least)  # no turn of direction in anybody
    t, ratio = t[keep_these].assign(middle=middle[keep_these]), ratio[:, keep_these]
    group = t["difference"].abs().round(9)  # coupled reactions change by the same amount: show one of each group
    first = ~group.duplicated().to_numpy()
    save(version, "consistent_changes", pd.DataFrame(dict(
        id=t["id"], name=[PLAIN.get(i, n) for i, n in zip(t["id"], t["name"])], ratio_median=t["middle"], ratio_min=ratio.min(0), ratio_max=ratio.max(0),
        group=group.factorize()[0], shown=first)))
    t, ratio = t[first], ratio[:, first]
    order = np.argsort(-np.abs(np.log(t["middle"].to_numpy())))[:top]
    order = order[np.argsort(t["middle"].to_numpy()[order])]
    t, ratio = t.iloc[order], ratio[:, order]
    fig, ax = plt.subplots(figsize=(7.2, .23 * len(t) + 1), layout="constrained")
    y = np.arange(len(t))
    for k in range(len(who)):
        ax.scatter(ratio[k], y, s=16, color=REST, linewidth=0, zorder=2, label="One person" if k == 0 else None)
    ax.scatter(t["middle"], y, s=44, color=BLUE, edgecolor=SURFACE, linewidth=1.2, zorder=3, label="Median")
    ax.axvline(1, color=INK2, lw=1.5, ls=(0, (4, 2.7)), zorder=1)
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"1/{1 / v:g}" if v < 1 else f"{v:g}"))
    short = lambda n: n if len(n) <= 46 else n[:46].rsplit(" ", 1)[0] + " …"
    ax.set_yticks(y, [f"{short(PLAIN.get(i, n or i))}  {i}" for n, i in zip(t["name"], t["id"])], fontsize=7)
    ax.set_xlabel("Flux in PKU divided by the flux when healthy")
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), ncols=2, fontsize=7.5)
    return keep(fig, "effects")


def left_out(table: pd.DataFrame) -> Path:
    """Each measured flux against what the other measurements and the network allow."""
    t = table[table["state"] == "done"].copy()
    scale = t["measured"]
    lo, hi = np.minimum(t["q05"] / scale, t["q95"] / scale), np.maximum(t["q05"] / scale, t["q95"] / scale)
    t = t.assign(lo=lo, hi=hi, mid=t["median"] / scale, sd=(t["measured_sd"] / scale).abs()).sort_values("mid").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.2, .22 * len(t) + 1), layout="constrained")
    y = np.arange(len(t))
    ax.barh(y, 4 * t["sd"], left=1 - 2 * t["sd"], height=.62, color="#cce3fd", zorder=1, label="Measured, ±2 standard deviations")
    ax.hlines(y, t["lo"], t["hi"], color=ORANGE, lw=2, zorder=2)
    ax.scatter(t["mid"], y, s=36, color=ORANGE, edgecolor=SURFACE, linewidth=1.2, zorder=3, label="Sampled without that measurement: median, 5 to 95 %")
    ax.axvline(1, color=INK2, lw=1.5, ls=(0, (4, 2.7)), zorder=1)
    ax.set_xscale("symlog", linthresh=2, linscale=1.2)
    plain = pd.read_csv(PROJECT_ROOT / "config" / "liver_fasting_bounds.csv").drop_duplicates("reaction").set_index("reaction")["name"]
    ax.set_yticks(y, [f"{plain.get(r, n)}  {r}" for n, r in zip(t["name"], t["reaction"])], fontsize=7)
    ax.set_xticks([0, .5, 1, 1.5, 2, 4, 8])
    ax.minorticks_off()
    ax.set_xlabel("Flux divided by the measured mean (linear up to 2, then logarithmic)")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylim(-.8, len(t) - .2)
    fig.legend(loc="outside upper center", ncols=2, fontsize=7.5)
    return keep(fig, "left_out")


def convergence(runs: pd.DataFrame) -> Path:
    """The two convergence figures of every run, with the limits they must respect."""
    r = runs[runs["state"] == "done"]
    groups = [g for g in ("average", "people", "hepg2", "sensitivity", "prediction") if (r["group"] == g).any()]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.3), layout="constrained", sharey=True)
    rng = np.random.default_rng(0)
    for ax, column, limit, text in ((axes[0], "rhat_max", 1.01, "limit 1.01"), (axes[1], "ess_min", 400, "limit 400")):
        for k, g in enumerate(groups):
            x = r.loc[r["group"] == g, column].astype(float)
            ax.scatter(x, k + rng.uniform(-.22, .22, len(x)), s=26, color=BLUE, edgecolor=SURFACE, linewidth=.8)
        ax.axvline(limit, color=INK2, lw=1.5, ls=(0, (4, 2.7)))
        ax.text(limit, len(groups) - .45, f" {text} ", color=INK2, fontsize=7.5, ha="left" if column == "ess_min" else "right", va="bottom")
        ax.set_ylim(len(groups) - .4, -.6)
    axes[0].set_yticks(range(len(groups)), [f"{NAMES[g]} ({(r['group'] == g).sum()})" for g in groups])
    axes[0].set_xlabel("Largest R-hat of any flux")
    axes[1].set(xlabel="Effective draws of the slowest flux", xlim=(0, None))
    return keep(fig, "convergence")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default=CURRENT)
    a = ap.parse_args()
    style()
    folder = io.base_dir() / a.version / "analysis"
    reach = pd.read_csv(folder / "reach.csv")
    print(phe_block(a.version))
    print(effects(a.version, pd.read_csv(folder / "contrast_pku_healthy.csv"), set(reach.loc[reach["bounds_differ"], "id"])))
    print(left_out(pd.read_csv(folder / "prediction_left_out.csv")))
    print(convergence(pd.read_csv(PLAN / "runs.csv")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
