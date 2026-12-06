"""Figure 1: from whole-body metabolism to a learnable graph (scale of the metabolic models and of the learning)."""

from __future__ import annotations

import glob
import json
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from ..data import load_graph
from . import style as ST
from . import wholebody as WB

CURRENCY = {"h", "h2o", "atp", "adp", "amp", "pi", "ppi", "nad", "nadh", "nadp", "nadph", "co2", "o2", "coa", "nh4",
            "na1", "k", "cl", "hco3", "fad", "fadh2", "h2o2", "so4", "gtp", "gdp", "utp", "udp", "ctp", "cdp"}
MODULE_SUBS = {"Phenylalanine metabolism", "Tyrosine metabolism", "Tetrahydrobiopterin metabolism"}
SHORT = {"phe_L": "Phe", "tyr_L": "Tyr", "thbpt": "BH4", "dhbpt": "BH2", "phpyr": "phenylpyruvate", "34hpp": "4-HPP",
         "hgentis": "homogentisate", "fum": "fumarate", "acac": "acetoacetate", "phlac": "phenyllactate", "pac": "phenylacetate",
         "thbpt4acam": "4a-OH-BH4", "34dhphe": "L-DOPA", "dopa": "dopamine", "4mlacac": "maleylacetoacetate"}


ORGAN_LABEL = {"Scord": "Spinal cord", "sIEC": "Small intestine", "Gall": "Gallbladder", "Agland": "Adrenal gl.",
               "Thyroidgland": "Thyroid gl.", "Pthyroidgland": "Parathyroid gl.", "Urinarybladder": "Bladder",
               "Nkcells": "NK cells", "CD4Tcells": "CD4 T cells", "Bcells": "B cells", "RBC": "Red blood cells",
               "Adipocytes": "Adipose tissue"}


def panel_wheel(ax, run: Path, wheel: dict, px: int = 3600, legend_cols: int = 3) -> None:
    img, ext = WB.render_edges(run, wheel, px)
    ax.imshow(img, extent=ext, interpolation="antialiased")
    ax.set_xlim(ext[0] * 1.1, ext[1] * 1.1)
    ax.set_ylim(ext[2] * 1.1, ext[3] * 1.1)
    ax.set_aspect("equal")
    ax.set_axis_off()
    texts, anchors = [], []
    for o, c, r in zip(wheel["organs"], wheel["centres"], wheel["radii"]):
        u = c / np.linalg.norm(c)
        p = c + u * (r + 0.07 * float(wheel["R"]))
        ha = "left" if u[0] > 0.25 else ("right" if u[0] < -0.25 else "center")
        texts.append(ax.text(*p, ORGAN_LABEL.get(o, o), fontsize=4.6, ha=ha, va="center", color=ST.TEXT))
        anchors.append(c + u * r)
    ST.repel(ax, texts, anchors=anchors, leader_min_px=40, color="#b0b0b0")
    ax.text(0, 0, "blood\n& biofluids", fontsize=5, ha="center", va="center", color=ST.TEXT, fontweight="bold")
    g = load_graph(str(run), "wholebody")
    ax.set_title(f"infant whole-body model (female, day 1), {len(wheel['organs'])} organs\n"
                 f"{g.n_mets:,} metabolites × {g.n_rxns:,} reactions · {g.S.nnz:,} stoichiometric incidences",
                 fontweight="normal", fontsize=5.5)
    items = [(s_, ST.SYSTEM_COLOR[s_]) for s_ in ST.ORGAN_SYSTEMS] + [("shared biofluid layer", ST.NEUTRAL)]
    ax.legend(handles=ST.legend_handles(items, size=3.5), loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=4.6,
              ncol=legend_cols, columnspacing=1.4, handletextpad=0.3)


def module_graph(run: Path):
    g = load_graph(str(run), "wholebody")
    S = sp.csc_matrix(g.S)
    rx = [j for j in range(g.n_rxns) if g.organ_r[j] == "Liver" and g.rxn_subsystem[j] in MODULE_SUBS]
    nodes_m, edges = {}, []
    for j in rx:
        for i, v in zip(S.indices[S.indptr[j]:S.indptr[j + 1]], S.data[S.indptr[j]:S.indptr[j + 1]]):
            base = g.mets[i].replace("Liver_", "").split("[")[0]
            if base in CURRENCY:
                continue
            nodes_m.setdefault(i, base)
            edges.append((j, i, v))
    return g, rx, nodes_m, edges


def panel_module(ax, run: Path) -> None:
    import igraph as ig
    from matplotlib.lines import Line2D
    g, rx, nodes_m, edges = module_graph(run)
    ids = {("r", j): k for k, j in enumerate(rx)}
    ids.update({("m", i): len(rx) + k for k, i in enumerate(nodes_m)})
    E = [(ids[("r", j)], ids[("m", i)]) for j, i, _ in edges]
    G = ig.Graph(n=len(ids), edges=E)
    pah = {k for k, j in enumerate(rx) if g.rxns[j] in ("Liver_PHETHPTOX2", "Liver_r0399")}
    keep = sorted({v for comp in G.connected_components() if pah & set(comp) for v in comp})
    new = {o: k for k, o in enumerate(keep)}
    G2 = ig.Graph(n=len(keep), edges=[(new[a_], new[b_]) for a_, b_ in E if a_ in new and b_ in new])
    xy = np.full((len(ids), 2), np.nan)
    xy[keep] = np.asarray(G2.layout_kamada_kawai(maxiter=20000, seed=None).coords)
    span = np.nanmax(xy, 0) - np.nanmin(xy, 0)
    for (j, i, v), (a_, b_) in zip(edges, E):
        if a_ in new and b_ in new:
            ax.plot(xy[[a_, b_], 0], xy[[a_, b_], 1], color=ST.SERIES[0] if v < 0 else ST.SERIES[1], lw=0.45, alpha=0.8, zorder=1)
    sub_col = {"Phenylalanine metabolism": ST.SERIES[2], "Tyrosine metabolism": ST.SERIES[6], "Tetrahydrobiopterin metabolism": ST.SERIES[3]}
    n_r = n_m = 0
    texts, anchors = [], []
    for k, j in enumerate(rx):
        if k not in new:
            continue
        n_r += 1
        ax.scatter(*xy[k], marker="s", s=22 if k in pah else 7, color=ST.SERIES[7] if k in pah else sub_col[g.rxn_subsystem[j]],
                   edgecolor="white" if k in pah else "none", linewidths=0.3, zorder=3)
        if k in pah:
            texts.append(ax.text(xy[k, 0] + 0.02 * span[0], xy[k, 1] - 0.02 * span[1], "PAH: " + g.rxns[j].replace("Liver_", ""),
                                 fontsize=4.6, color="#b02a2a", fontweight="bold", zorder=4, ha="left", va="top"))
            anchors.append(xy[k])
    names = {}
    for k, (i, base) in enumerate(nodes_m.items()):
        if len(rx) + k in new:
            names.setdefault(base, []).append(i)
    for k, (i, base) in enumerate(nodes_m.items()):
        q = len(rx) + k
        if q not in new:
            continue
        n_m += 1
        ax.scatter(*xy[q], s=6, color="#b8b8b8", edgecolor="none", zorder=2)
        if base in SHORT:
            comp = g.mets[i].split("[")[-1].rstrip("]") if len(names[base]) > 1 else ""
            texts.append(ax.text(xy[q, 0] + 0.012 * span[0], xy[q, 1] + 0.012 * span[1], SHORT[base] + (f" [{comp}]" if comp else ""),
                                 fontsize=4.5, zorder=4, ha="left", va="bottom", color=ST.TEXT))
            anchors.append(xy[q])
    ax.set_axis_off()
    ax.margins(0.08)
    ST.repel(ax, texts, anchors=anchors, obstacles=xy[keep], leader_min_px=8)
    ax.set_title(f"liver Phe/Tyr/BH4 module around PAH\n{n_r} reactions, {n_m} metabolites (currency metabolites hidden)",
                 fontweight="normal", fontsize=5.5)
    items = [("PAH", ST.SERIES[7]), ("Phe metabolism", ST.SERIES[2]), ("Tyr metabolism", ST.SERIES[6]),
             ("BH4 metabolism", ST.SERIES[3])]
    hs = ST.legend_handles(items, marker="s", size=3) + ST.legend_handles([("metabolite", "#b8b8b8")], size=3)
    hs += [Line2D([], [], color=ST.SERIES[0], lw=0.8, label="consumes (S < 0)"), Line2D([], [], color=ST.SERIES[1], lw=0.8, label="produces (S > 0)")]
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=4.5, columnspacing=1.0, handletextpad=0.4,
              handlelength=1.2)


def _orders(g, kind: str) -> tuple[np.ndarray, np.ndarray]:
    if kind == "wholebody":
        order_o = [o for s in ST.ORGAN_SYSTEMS for o in ST.ORGAN_SYSTEMS[s]] + [""]
        rank = {o: k for k, o in enumerate(order_o)}
        r = np.lexsort((np.arange(g.n_mets), [rank.get(o, len(rank)) for o in g.organ_m]))
        c = np.lexsort((np.arange(g.n_rxns), [rank.get(o, len(rank)) for o in g.organ_r]))
        return r, c
    comps = np.array(g.met_comp)
    r = np.lexsort((np.arange(g.n_mets), comps))
    subs = np.array(g.rxn_subsystem)
    c = np.lexsort((np.arange(g.n_rxns), subs))
    return r, c


def panel_sparsity(axes, run: Path) -> None:
    for ax, kind, label in zip(axes, ("wholebody", "humangem", "redhuman"),
                               ("infant whole body", "Human-GEM v2.1.1", "single cell (reduced Recon3)")):
        g = load_graph(str(run), kind)
        r, c = _orders(g, kind)
        img = WB.sparsity_image(g.S, r, c, 1400 if kind == "wholebody" else 700)
        ax.imshow(img, aspect="auto", interpolation="antialiased")
        ax.set_xticks([]); ax.set_yticks([])
        for s_ in ax.spines.values():
            s_.set_visible(True); s_.set_linewidth(0.3); s_.set_color("#9a9a9a")
        ax.set_title(f"{label}\nS: {g.n_mets:,} × {g.n_rxns:,}, {g.S.nnz:,} non-zeros", fontweight="normal", fontsize=5)
    axes[0].set_ylabel("metabolites (by organ)")
    axes[0].set_xlabel("reactions (by organ)")
    axes[0].legend(handles=ST.legend_handles([("substrate (S < 0)", "#257de0"), ("product (S > 0)", "#f47230")], marker="s", size=3),
                   loc="upper right", fontsize=4.4)


def panel_lpgraph(ax) -> None:
    mets_l = [("Phe", 3.0), ("O₂", 2.0), ("BH4", 1.0)]
    mets_r = [("Tyr", 3.0), ("4a-OH-BH4", 2.0), ("BH2 + H₂O", 1.0)]
    rx = [("PHETHPTOX2", 2.6), ("r0399", 1.4)]
    for name, y in mets_l:
        ax.scatter(0, y, s=60, color="#d9d9d9", zorder=3); ax.text(-0.18, y, name, ha="right", va="center", fontsize=5.5)
    for name, y in mets_r:
        ax.scatter(2, y, s=60, color="#d9d9d9", zorder=3); ax.text(2.18, y, name, ha="left", va="center", fontsize=5.5)
    for name, y in rx:
        ax.add_patch(FancyBboxPatch((0.82, y - 0.13), 0.36, 0.26, boxstyle="round,pad=0.02", color="#ec4647", zorder=3))
        ax.text(1.0, y + 0.27, name, ha="center", fontsize=4.8, color="#bf2f2f")
        for _, ym in mets_l:
            ax.add_patch(FancyArrowPatch((0.05, ym), (0.82, y), arrowstyle="-", lw=0.6, color=ST.SERIES[0], zorder=1))
    for (_, ym), y in [((None, 3.0), 2.6), ((None, 2.0), 2.6), ((None, 3.0), 1.4), ((None, 1.0), 1.4)]:
        ax.add_patch(FancyArrowPatch((1.18, y), (1.95, ym), arrowstyle="-", lw=0.6, color=ST.SERIES[1], zorder=1))
    ax.text(0.42, 3.35, "substrate channel  (S < 0)", fontsize=4.8, color=ST.SERIES[0], ha="center")
    ax.text(1.58, 3.35, "product channel  (S > 0)", fontsize=4.8, color=ST.SERIES[1], ha="center")
    txt = ("LP:  max v_EX(m)   s.t.   S v = 0,   lb ≤ v ≤ ub\n"
           "healthy arm:  Σ v_PAH ≥ 0.75 z        PKU arm:  v_PAH = 0\n"
           "message passing:  reactions ← Subᵀ, Prodᵀ;   metabolites ← Sub, Prod   (weights log1p|S|)")
    ax.text(1.0, 0.25, txt, ha="center", va="top", fontsize=4.8, linespacing=1.6, family="monospace")
    ax.set_xlim(-1.0, 3.0); ax.set_ylim(-0.6, 3.6)
    ax.set_axis_off()
    ax.set_title("PAH as a signed bipartite LP graph", fontweight="normal", fontsize=5.5)


def _log_lps(run: Path, name: str) -> int:
    import re
    p = run / "logs" / f"{name}.log"
    if not p.exists():
        return 0
    hits = re.findall(r"(\d+) LPs", p.read_text())
    return int(hits[-1]) if hits else 0


def lp_counts(run: Path) -> dict[str, int]:
    man = json.loads((run / "manifest.json").read_text())["stages"]
    out = {k: int(man.get(k, {}).get("n_solves", 0)) for k in ("atlas_redhuman", "l2", "atlas_humangem")}
    out["l4"] = _log_lps(run, "l4")
    g = load_graph(str(run), "redhuman")
    out["l6"] = 3 * g.n_rxns if (run / "l6.npz").exists() else 0          # FVA min, max and knockout per reaction
    lab = 0
    for f in glob.glob(str(run / "logs" / "label.log")):
        import re
        lab = sum(int(x) for x in re.findall(r"perturbations, (\d+) LPs", Path(f).read_text()))
    out["verifier"] = lab
    return out


def gpu_summary(run: Path) -> dict:
    import sqlite3
    recs = [json.loads(Path(p).read_text()) for p in glob.glob(str(run / "gpu" / "*" / "*" / "record.json"))]
    sec = sum(r.get("seconds", 0) for r in recs)
    import datetime as dt
    trials = 0
    for db in glob.glob(str(run / "gpu" / "d*" / "optuna.db")):      # GPU time counts abandoned searches too
        con = sqlite3.connect(db)
        rows = con.execute("select datetime_start, datetime_complete from trials where datetime_complete is not null").fetchall()
        if Path(db).parent.name in ("d1", "d2"):
            trials += con.execute("select count(*) from trials").fetchone()[0]
        for a_, b_ in rows:
            sec += (dt.datetime.fromisoformat(b_) - dt.datetime.fromisoformat(a_)).total_seconds()
    for stage in ("pretrain", "midtrain*"):
        for h in glob.glob(str(run / "gpu" / stage / "*" / "history.json")) + glob.glob(str(run / "gpu" / stage / "history.json")):
            hist = json.loads(Path(h).read_text())
            last = hist[-1] if isinstance(hist, list) and hist else {}
            sec += float(last.get("seconds", 0)) if isinstance(last, dict) else 0
    params = max((r.get("params", 0) for r in recs), default=0)
    return {"runs": len(recs), "trials": trials, "gpu_h": sec / 3600, "max_params": params}


def scale_numbers(run: Path) -> list[tuple[str, str]]:
    rows = []
    for kind, label in (("redhuman", "single-cell graph (reduced Recon3)"), ("humangem", "Human-GEM graph"),
                        ("wholebody", "infant whole-body graph")):
        g = load_graph(str(run), kind)
        rows.append((label, f"{g.n_mets + g.n_rxns:,} nodes · {g.S.nnz:,} incidences"))
    A = np.load(run / "atlas_redhuman.npz")
    nd, nm = A["H"].shape
    prov = np.r_[A["prov_H"].ravel(), A["prov_D"].ravel()]
    cert = int((prov == 2).sum())
    rows.append(("exact defect atlas (single cell)", f"{nd} defects × {nm} markers × 2 arms = {2 * nd * nm:,} optimal values"))
    lp = lp_counts(run)
    total = sum(lp.values())
    rows.append(("linear programs solved (all label sets)", f"{total:,} LPs, plus {cert:,} atlas values certified without an LP"))
    gs = gpu_summary(run)
    par = f" · up to {gs['max_params'] / 1e6:.2f} M parameters" if gs["max_params"] else ""
    rows.append(("graph networks trained", f"{gs['runs']} full runs + {gs['trials']} search trials · {gs['gpu_h']:.1f} GPU-hours{par}"))
    return rows


def panel_scale(ax, run: Path) -> None:
    rows = scale_numbers(run)
    ax.set_axis_off()
    n = len(rows)
    for k, (a_, b_) in enumerate(rows):
        y = 1 - k / n
        ax.text(0.0, y, a_, fontsize=4.6, color=ST.TEXT_SECONDARY, va="top", transform=ax.transAxes)
        ax.text(0.0, y - 0.36 / n, b_, fontsize=5.2, color=ST.TEXT, va="top", transform=ax.transAxes)
    ax.set_title("scale of the study", fontweight="normal", fontsize=5.5)


def make(run: Path, out: Path, journal: str = "nature") -> None:
    J = ST.setup(journal)
    cache = run / "figures_cache" / "organ_wheel.npz"
    wheel = WB.organ_wheel(run, cache)
    inputs = [cache, run / "manifest.json", run / "atlas_redhuman.npz"]
    W = ST.mm(J["double"])
    fig = plt.figure(figsize=(W, ST.mm(226)))
    gs = GridSpec(3, 3, figure=fig, height_ratios=[1.6, 0.62, 0.56], width_ratios=[1, 1, 1], hspace=0.36, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, :2]); panel_wheel(ax_a, run, wheel)
    ax_b = fig.add_subplot(gs[0, 2]); panel_module(ax_b, run)
    sub = gs[1, :].subgridspec(1, 3, width_ratios=[1.6, 1.0, 1.0], wspace=0.22)
    axes = [fig.add_subplot(sub[0, k]) for k in range(3)]
    panel_sparsity(axes, run)
    ax_d = fig.add_subplot(gs[2, :2]); panel_lpgraph(ax_d)
    ax_e = fig.add_subplot(gs[2, 2]); panel_scale(ax_e, run)
    ST.place_letters(fig, [(ax_a, "a"), (ax_b, "b"), (axes[0], "c"), (ax_d, "d"), (ax_e, "e")])
    ST.save(fig, out, "Fig1", inputs, "scale of the metabolic models and of the learning (assembled)", assembled=True)
    f, a = plt.subplots(figsize=(ST.mm(150), ST.mm(165))); panel_wheel(a, run, wheel, px=4400); ST.save(f, out / "panels", "Fig1a_organ_wheel", inputs)
    f, a = plt.subplots(figsize=(ST.mm(89), ST.mm(110))); panel_module(a, run); ST.save(f, out / "panels", "Fig1b_liver_module", inputs)
    f, axs = plt.subplots(1, 3, figsize=(ST.mm(183), ST.mm(62)), gridspec_kw={"width_ratios": [1.6, 1, 1]}); panel_sparsity(axs, run)
    ST.save(f, out / "panels", "Fig1c_stoichiometric_matrices", inputs)
    f, a = plt.subplots(figsize=(ST.mm(110), ST.mm(55))); panel_lpgraph(a); ST.save(f, out / "panels", "Fig1d_lp_graph", inputs)
    f, a = plt.subplots(figsize=(ST.mm(89), ST.mm(50))); panel_scale(a, run); ST.save(f, out / "panels", "Fig1e_scale", inputs)
