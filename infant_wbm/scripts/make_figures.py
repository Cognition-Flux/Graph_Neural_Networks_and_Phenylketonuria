"""Figures and Markdown tables of the PKU knockout results (pass 1), from the JSON files `run_iem.py` writes.

    uv run python scripts/make_figures.py

Reads $PKU_WBM_DATA/results/p1/iem/*.json, writes PNGs to docs/figures/ and the tables to
$PKU_WBM_DATA/results/p1/report_tables.md. A figure whose inputs are missing is skipped.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pku_wbm.paths import results_dir  # noqa: E402
from pku_wbm.report import style  # noqa: E402

IEM = results_dir() / "p1" / "iem"
FIGS = ROOT / "docs" / "figures"
NAMES = {"phe_L": "Phenylalanine", "tyr_L": "Tyrosine", "phpyr": "Phenylpyruvate", "phlac": "Phenyllactate",
         "34hpl": "4-Hydroxyphenyllactate", "pac": "Phenylacetate", "2hyoxplac": "2-Hydroxyphenylacetate",
         "4hphac": "4-Hydroxyphenylacetate", "pheacgln": "Phenylacetylglutamine",
         # newborn-screening markers, named as in the model's metNames
         "ala_L": "Alanine", "arg_L": "Arginine", "argsuc": "Argininosuccinate", "asp_L": "Aspartate",
         "crn": "Carnitine", "c10crn": "Decanoylcarnitine", "ttdcrn": "Tetradecenoylcarnitine",
         "pmtcrn": "Palmitoylcarnitine", "acrn": "Acetylcarnitine", "pcrn": "Propionylcarnitine",
         "c4crn": "Butyrylcarnitine", "ivcrn": "Isovalerylcarnitine", "c51crn": "Tiglylcarnitine",
         "c6crn": "Hexanoylcarnitine", "c8crn": "Octanoylcarnitine", "c81crn": "Octenoylcarnitine (not in the model)",
         "citr_L": "Citrulline", "glu_L": "Glutamate", "c5dc": "Glutarylcarnitine", "gly": "Glycine",
         "hmcr": "Homocitrulline", "his_L": "Histidine", "met_L": "Methionine", "orn_D": "D-Ornithine",
         "pro_L": "Proline", "thr_L": "Threonine", "trp_L": "Tryptophan", "val_L": "Valine"}


def load(name: str) -> dict | None:
    path = IEM / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def num(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def change(h, d) -> float:
    """Relative change in PKU, in percent (NaN if the healthy value is 0 or either is missing)."""
    h, d = num(h), num(d)
    return 100.0 * (d - h) / h if h == h and d == d and h != 0 else float("nan")


def marker(rxn: str) -> str:
    return rxn.replace("DM_", "").replace("[bc]", "")


def table_of(run: dict) -> dict[str, tuple[str, str]]:
    return {marker(r[1]): (r[2], r[3]) for r in run["table"]}


def theirs_of(run: dict) -> dict[str, tuple[str, str]]:
    return {marker(c["rxn"]): (c["theirs_healthy"], c["theirs_disease"]) for c in run.get("comparison", [])}


def md_table(header: list[str], rows: list[list]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def fmt(x, digits: int = 4) -> str:
    v = num(x)
    return "–" if v != v else f"{v:.{digits}g}"


def growth(run: dict, digits: int = 6) -> str:
    """max v_Whole of the setup; 'not solved' where the growth LP was skipped (its bound changes no optimum)."""
    return "not solved" if run.get("f") is None else f"{run['f']:.{digits}f}"


def pct(x) -> str:
    return "–" if x != x else f"{x:+.1f} %"


# ---------------------------------------------------------------- figures

def dot_compare(ax, labels: list[str], series: dict[str, list[float]], xlabel: str, reference: str | None = None,
                dodge: float = 0.0):
    """One row per label, one mark per series. `reference` (a series name) is drawn as an open neutral ring.
    `dodge` puts the other series side by side within a row, for values that coincide."""
    y = list(range(len(labels)))[::-1]
    colours = iter(style.SERIES)
    filled = [name for name in series if name != reference]
    for name, values in series.items():
        if name == reference:
            ax.scatter(values, y, s=90, facecolors="none", edgecolors=style.NEUTRAL, linewidths=1.6, label=name,
                       zorder=2)
        else:
            shift = dodge * ((len(filled) - 1) / 2 - filled.index(name))
            ax.scatter(values, [v + shift for v in y], s=34, color=next(colours), edgecolors=style.SURFACE,
                       linewidths=1.2, label=name, zorder=3)
    ax.set_yticks(list(y), labels)
    ax.set_ylim(-0.7, len(labels) - 0.3)
    ax.axvline(0, color=style.TEXT_SECONDARY, linewidth=0.8, zorder=1)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel(xlabel)


def fig_markers(tables: list[tuple[str, dict, dict]], path: Path, reference: str, ours: str) -> None:
    """Relative change per marker, one panel per table, stacked: `tables` = [(panel title, our table, their table)]."""
    tables = [t for t in tables if t[1]]
    if not tables:
        return
    rows = [len(t[1]) for t in tables]
    fig, axes = plt.subplots(len(tables), 1, figsize=(6.8, 0.27 * sum(rows) + 1.25 * len(tables) + 0.5),
                             height_ratios=[r + 2.5 for r in rows], squeeze=False, sharex=True)
    unsolved = False
    for ax, (title, mine, theirs) in zip(axes[:, 0], tables):
        labels = list(mine)
        series = {}
        if theirs:
            series[reference] = [change(*theirs.get(k, ("", ""))) for k in labels]
        series[ours] = [change(*mine[k]) for k in labels]
        unsolved |= bool(theirs) and any(a == a and b != b for a, b in zip(series[reference], series[ours]))
        dot_compare(ax, [NAMES.get(k, k) for k in labels], series, "", reference)
        ax.set_title(title)
    axes[-1, 0].set_xlabel("change of the maximal blood demand flux in PKU (%)")
    axes[-1, 0].legend(loc="upper center", bbox_to_anchor=(0.5, -2.6 / (rows[-1] + 2.5)), ncols=2)
    if unsolved:
        fig.text(0.02, -0.01, "A ring without a dot: the port did not solve that LP in this pass.", ha="left",
                 va="top", fontsize=8, color=style.TEXT_SECONDARY)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_diet(run: dict, path: Path) -> None:
    arms = {r["label"]: r for r in run["runs"]}
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.4))
    for ax, key, base, unit, title in ((axes[0], "Phe", 10.0, "allowed dietary Phe (mmol/day)", "Phe restriction"),
                                       (axes[1], "Tyr", 1.5, "allowed dietary Tyr (mmol/day)", "Tyr supplement")):
        rows = sorted(((base * (1 + float(lab.split()[-1])), r) for lab, r in arms.items() if lab.startswith(key)),
                      key=lambda t: t[0])
        if not rows:
            continue
        x = [t[0] for t in rows]
        for i, (state, col) in enumerate((("healthy", 2), ("PKU", 3))):
            ours = [num(t[1]["table"][0][col]) for t in rows]
            ax.plot(x, ours, marker="o", color=style.SERIES[i], markeredgecolor=style.SURFACE, label=f"{state}, port")
            theirs = [num(t[1]["comparison"][0]["theirs_healthy" if col == 2 else "theirs_disease"])
                      if t[1].get("comparison") else float("nan") for t in rows]
            ax.scatter(x, theirs, s=95, facecolors="none", edgecolors=style.NEUTRAL, linewidths=1.6, zorder=2,
                       label="authors' stored value" if i == 0 else None)
            ax.annotate(state, (x[-1], ours[-1]), xytext=(6, 0), textcoords="offset points", va="center",
                        color=style.TEXT, fontsize=8.5)
        ax.set_xlabel(unit)
        ax.set_ylabel(f"maximal blood {key} demand (mmol/day)")
        ax.set_title(title)
        ax.margins(x=0.12)
    axes[0].legend(loc="upper left")
    fig.savefig(path)
    plt.close(fig)


def fig_days(runs: dict[str, dict], path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.4))
    for ax, met, title in ((axes[0], "phe_L", "Phenylalanine"), (axes[1], "tyr_L", "Tyrosine")):
        for sex, style_ in (("female", "-"), ("male", "--")):
            run = runs.get(sex)
            if not run:
                continue
            days = [r["timepoint"] for r in run["runs"]]
            for i, (state, col) in enumerate((("healthy", 0), ("PKU", 1))):
                vals = [num(table_of(r)[met][col]) for r in run["runs"]]
                ax.plot(days, vals, style_, marker="o" if sex == "female" else "s", color=style.SERIES[i],
                        markeredgecolor=style.SURFACE, label=f"{state}, {sex}")
                ax.annotate(f"{state} {'♀' if sex == 'female' else '♂'}", (days[-1], vals[-1]), xytext=(6, 0),
                            textcoords="offset points", va="center", color=style.TEXT, fontsize=8)
        ax.set_xticks([1, 90, 180])
        ax.set_xlabel("age (days)")
        ax.set_ylabel("maximal blood demand (mmol/day)")
        ax.set_title(title)
        ax.margins(x=0.14)
    axes[0].legend(loc="center left", ncols=1)
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------- main

def main() -> int:
    style.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    out = ["# Tables of the PKU knockout runs (generated by scripts/make_figures.py)\n"]

    # day 1, the authors' network
    panels = []
    for name, title in (("pku2_female_built", "Female, day 1 (2 markers)"), ("nbs_male_built", "Male, day 1 (30 markers)")):
        d = load(name)
        if not d:
            continue
        run = d["runs"][0]
        mine, theirs = table_of(run), theirs_of(run)
        panels.append((title, mine, theirs))
        rows = [[NAMES.get(k, k), fmt(theirs.get(k, ("", ""))[0]), fmt(theirs.get(k, ("", ""))[1]), fmt(h, 5),
                 fmt(dv, 5), pct(change(*theirs.get(k, ("", "")))), pct(change(h, dv))] for k, (h, dv) in mine.items()]
        out.append(f"## {title}: max Whole f = {growth(run, 7)}, z = {run['z']:.6f}\n\n" + md_table(
            ["Marker", "Authors healthy", "Authors PKU", "Port healthy", "Port PKU", "Authors change", "Port change"],
            rows))
    fig_markers(panels, FIGS / "port_markers_day1.png", "authors' stored value", "port")

    d = load("diet_female_built")
    if d:
        fig_diet(d, FIGS / "port_diet_arms.png")
        rows = [[r["label"], fmt(r["comparison"][0]["theirs_healthy"]) if r["comparison"] else "–",
                 fmt(r["comparison"][0]["theirs_disease"]) if r["comparison"] else "–", fmt(r["table"][0][2], 5),
                 fmt(r["table"][0][3], 5)] for r in d["runs"]]
        out.append("## Diet arms, female day 1\n\n" + md_table(
            ["Arm", "Authors healthy", "Authors PKU", "Port healthy", "Port PKU"], rows))

    days = {sex: load(f"table2_{sex}_built_corrected_pku2_days1-90-180") for sex in ("female", "male")}
    if any(days.values()):
        fig_days(days, FIGS / "port_days.png")
        rows = []
        for sex, d in days.items():
            for r in (d["runs"] if d else []):
                t = table_of(r)
                rows.append([sex, r["timepoint"], growth(r), fmt(t["phe_L"][0], 5), fmt(t["phe_L"][1], 5),
                             pct(change(*t["phe_L"])), fmt(t["tyr_L"][0], 5), fmt(t["tyr_L"][1], 5),
                             pct(change(*t["tyr_L"]))])
        out.append("## Days 1, 90 and 180 (each day's own model)\n\n" + md_table(
            ["Sex", "Day", "max Whole f", "Phe healthy", "Phe PKU", "Phe change", "Tyr healthy", "Tyr PKU",
             "Tyr change"], rows))

    # the PKU marker set on both networks
    variants = [("pku_female_built", "Recon3D port"),
                ("pku2_female_built_hgem_protons_gate0", "Human-GEM v0, PAH in the original organs"),
                ("pku_female_built_hgem_protons_gate10", "Human-GEM v0, PAH only where expressed")]
    got = [(label, load(name)) for name, label in variants]
    got = [(label, d["runs"][0]) for label, d in got if d]
    if got:
        labels = list(table_of(got[0][1]))
        fig, ax = plt.subplots(figsize=(6.6, 0.42 * len(labels) + 1.3))
        dot_compare(ax, [NAMES.get(k, k) for k in labels],
                    {label: [change(*table_of(run).get(k, ("", ""))) for k in labels] for label, run in got},
                    "change of the maximal blood demand flux in PKU (%)", dodge=0.24)
        ax.set_title("PKU markers on both networks, female day 1")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1 - 0.3 / len(labels)), ncols=1)
        fig.savefig(FIGS / "humangem_markers.png")
        plt.close(fig)
        header = ["Marker"] + [f"{label}: healthy → PKU" for label, _ in got]
        rows = [[NAMES.get(k, k)] + [f"{fmt(table_of(run).get(k, ('', ''))[0], 5)} → "
                                       f"{fmt(table_of(run).get(k, ('', ''))[1], 5)}" for _, run in got] for k in labels]
        rows.append(["max Whole f"] + [growth(run) for _, run in got])
        rows.append(["z (max Σ PAH)"] + [fmt(run["z"], 6) for _, run in got])
        out.append("## PKU markers on both networks, female day 1\n\n" + md_table(header, rows))

    # the microbiome-study setup (v_Whole fixed at 1, one analysis per marker)
    rows = []
    for path in sorted(IEM.glob("micro_*.json")):
        d = json.loads(path.read_text())
        for r in d["runs"]:
            t = r["table"][0]
            rows.append([path.stem.replace("micro_", "").replace("_pku2", ""), NAMES.get(marker(t[1]), t[1]),
                         fmt(r["z"], 5), fmt(t[2], 5), fmt(t[3], 5), pct(change(t[2], t[3]))])
    if rows:
        out.append("## Day-2 female model with and without a gut community (v_Whole = 1)\n\n" + md_table(
            ["Model", "Marker", "z (max Σ PAH)", "Healthy", "PKU", "Change"], rows))

    path = results_dir() / "p1" / "report_tables.md"
    path.write_text("\n".join(out))
    print(f"wrote {path} and the figures in {FIGS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
