"""Figure 2: an exact atlas of the enzyme defects of the single-cell model (531 defects x 120 markers x 2 arms)."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

from ..data import load_atlas, load_graph
from ..interpret.run import SUPERCLASSES, superclass
from . import style as ST

SYMBOL = {"5053": "PAH", "2643": "GCH1", "5805": "PTS", "6697": "SPR", "5860": "QDPR", "5092": "PCBD1", "3242": "HPD",
          "3081": "HGD", "2184": "FAH", "7054": "TH", "7299": "TYR", "2805": "GOT1", "1644": "DDC", "2954": "GSTZ1",
          "3712": "IVD", "445": "ASS1", "5009": "OTC", "875": "CBS", "4594": "MMUT", "593": "BCKDHA", "34": "ACADM",
          "10249": "GLYAT", "259307": "IL4I1", "412": "STS", "1719": "DHFR"}
MET_NAME = {"phe_L_e": "Phe", "phpyr_e": "phenylpyruvate", "phlac_e": "phenyllactate", "pac_e": "phenylacetate",
            "pheacgln_e": "phenylacetyl-Gln", "2hyoxplac_e": "2-OH-phenylacetate", "tyr_L_e": "Tyr",
            "34hpp_e": "4-OH-phenylpyruvate", "34hpl_e": "4-OH-phenyllactate", "4hphac_e": "4-OH-phenylacetate",
            "hgentis_e": "homogentisate", "actyr_e": "N-acetyl-Tyr", "thbpt_e": "BH4", "dhbpt_e": "BH2", "CE2705_e": "qBH2",
            "HC01361_e": "dihydroneopterin", "34dhphe_e": "L-DOPA", "dopa_e": "dopamine", "trp_L_e": "Trp", "srtn_e": "serotonin",
            "leu_L_e": "Leu", "ivcrn_e": "isovalerylcarnitine", "met_L_e": "Met", "arg_L_e": "Arg", "urea_e": "urea"}
SC_COLOR = dict(zip(SUPERCLASSES, ST.SERIES + [ST.NEUTRAL]))
PKU_GROUPS = [("Phe overflow", ["phe_L_e", "phpyr_e", "phlac_e", "pac_e", "2hyoxplac_e", "pheacgln_e"]),
              ("Tyr and catabolites", ["tyr_L_e", "34hpp_e", "34hpl_e", "4hphac_e", "hgentis_e"]),
              ("Pterins", ["thbpt_e", "dhbpt_e", "CE2705_e"])]


def data(run: Path) -> dict:
    at = load_atlas(run)
    info = json.loads((run / "network_redhuman.json").read_text())
    sp = json.loads((run / "splits.json").read_text())["redhuman"]
    g = load_graph(str(run), "redhuman")
    s, E = at.s, at.E()
    alpha = at.alpha()
    sub = [Counter(g.rxn_subsystem[r] for r in d["rxns"]).most_common(1)[0][0] for d in at.defects]
    sc = [superclass(x) for x in sub]
    label = [next((SYMBOL[x] for x in d["genes"] if x in SYMBOL), "") for d in at.defects]
    frac = 1 - float(np.nansum(E ** 2) / np.nansum(s ** 2))
    return {"at": at, "info": info, "sp": sp, "g": g, "s": s, "E": E, "alpha": alpha, "sc": sc, "label": label,
            "z": np.array([d["z"] for d in at.defects]), "frac_generic": frac,
            "leader": np.asarray(sp["label_leader"]), "named": {k: int(v) for k, v in sp["named"].items()}}


def panel_heatmap(fig, spec, D: dict) -> None:
    from scipy.cluster.hierarchy import leaves_list, linkage
    s, E = D["s"], np.nan_to_num(D["E"])
    rows = leaves_list(linkage(np.nan_to_num(s), "average", metric="euclidean"))
    cols = leaves_list(linkage(np.nan_to_num(s).T, "average", metric="euclidean"))
    gs = GridSpecFromSubplotSpec(2, 3, subplot_spec=spec, width_ratios=[0.035, 0.035, 1], height_ratios=[0.07, 1], wspace=0.02, hspace=0.02)
    ax = fig.add_subplot(gs[1, 2])
    im = ax.imshow(s[rows][:, cols], aspect="auto", cmap=ST.DIVERGING, vmin=-1, vmax=1, rasterized=True)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.set_xlabel(f"{s.shape[1]} markers (clustered)")
    pos = {int(r): k for k, r in enumerate(rows)}
    names = ["PAH", "QDPR", "PCBD1", "GCH1", "PTS", "SPR"]
    ks = np.array([pos[D["named"][n]] for n in names if n in D["named"]], float)
    names = [n for n in names if n in D["named"]]
    ys = ST.spread_1d(ks, min_gap=0.032 * s.shape[0], lo=0, hi=s.shape[0] - 1)
    for name, k, y in zip(names, ks, ys):
        ax.annotate(name, xy=(s.shape[1] - 0.5, k), xytext=(s.shape[1] + 7, y), fontsize=5, va="center",
                    fontweight="bold" if name == "PAH" else "normal",
                    arrowprops=dict(arrowstyle="-", lw=0.35, color=ST.TEXT_SECONDARY, shrinkA=0, shrinkB=1), annotation_clip=False)
    a1 = fig.add_subplot(gs[1, 0])
    a1.imshow(D["alpha"][rows, None], aspect="auto", cmap=ST.SEQUENTIAL, vmin=0, vmax=np.nanquantile(D["alpha"], 0.98), rasterized=True)
    a1.set_xticks([0]); a1.set_xticklabels(["α"], fontsize=5); a1.set_yticks([])
    a1.set_ylabel(f"{s.shape[0]} enzyme defects (clustered)")
    a2 = fig.add_subplot(gs[1, 1])
    cols_sc = np.array([[int(int(c[1:3], 16)), int(c[3:5], 16), int(c[5:7], 16)] for c in (SC_COLOR[x] for x in np.array(D["sc"])[rows])])[:, None, :]
    a2.imshow(cols_sc.astype(np.uint8), aspect="auto", rasterized=True)
    a2.set_xticks([0]); a2.set_xticklabels(["class"], fontsize=5); a2.set_yticks([])
    a3 = fig.add_subplot(gs[0, 2])
    a3.imshow(D["at"].c[cols][None, :], aspect="auto", cmap=ST.DIVERGING, vmin=-1, vmax=1)
    a3.set_xticks([]); a3.set_yticks([0]); a3.set_yticklabels(["c"], fontsize=5)
    cax = ax.inset_axes([1.0 + 0.11, 0.0, 0.025, 0.28])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("shift s = d − h", fontsize=5)
    cb.ax.tick_params(labelsize=4.5, width=0.3, length=1.5)


def panel_generic(ax_c, ax_a, D: dict) -> None:
    c = D["at"].c
    o = np.argsort(-c)
    ax_c.bar(np.arange(len(c)), c[o], width=1.0, color=np.where(c[o] >= 0, "#f6ad7f", "#7fb0ea"), linewidth=0)
    ax_c.set_xlim(-0.5, len(c) - 0.5)
    ax_c.set_xlabel("markers (sorted)")
    ax_c.set_ylabel("generic profile c")
    ax_c.set_title(f"one drain profile = {100 * D['frac_generic']:.0f} % of the signal", fontweight="normal")
    sc = np.array(D["sc"])
    for k in SUPERCLASSES:
        m = sc == k
        if m.any():
            ax_a.scatter(np.log10(D["z"][m]), D["alpha"][m], s=2.5, color=SC_COLOR[k], lw=0, label=k, rasterized=True)
    for name in ("PAH", "GCH1", "QDPR"):
        i = D["named"][name]
        ax_a.annotate(name, (np.log10(D["z"][i]), D["alpha"][i]), xytext=(4, 4), textcoords="offset points", fontsize=5)
    ax_a.set_xlabel("log10 maximal flux z")
    ax_a.set_ylabel("drain magnitude α")


def panel_similarity(ax, D: dict, k: int = 6) -> None:
    import igraph as ig
    lead = D["leader"]
    idx = np.flatnonzero((lead == np.arange(len(lead))) & np.isfinite(D["E"]).all(1))
    for name in D["named"].values():
        if name not in idx:
            idx = np.append(idx, name)
    E = np.nan_to_num(D["E"][idx])
    nrm = np.linalg.norm(E, axis=1) + 1e-12
    C = (E @ E.T) / np.outer(nrm, nrm)
    np.fill_diagonal(C, -1)
    edges = set()
    for a in range(len(idx)):
        for b in np.argsort(-C[a])[:k]:
            if C[a, b] > 0.3:
                edges.add((min(a, b), max(a, b)))
    G = ig.Graph(n=len(idx), edges=list(edges))
    import random
    random.seed(3)
    xy = np.asarray(G.layout_fruchterman_reingold(niter=800).coords)
    for a, b in edges:
        ax.plot(xy[[a, b], 0], xy[[a, b], 1], color="#d0d0d0", lw=0.25, zorder=1)
    sc = np.array(D["sc"])[idx]
    size = 2 + 10 * np.clip(nrm / np.quantile(nrm, 0.95), 0, 1)
    for kk in SUPERCLASSES:
        m = sc == kk
        ax.scatter(xy[m, 0], xy[m, 1], s=size[m], color=SC_COLOR[kk], lw=0, zorder=2, label=kk)
    lab = np.array(D["label"])[idx]
    ax.set_axis_off()
    ax.margins(0.06)
    span = xy.max(0) - xy.min(0)
    texts, anchors = [], []
    for q, name in enumerate(lab):
        if name in ("PAH", "QDPR", "PCBD1", "GCH1", "PTS", "SPR", "HPD", "HGD", "FAH", "TH", "TYR", "IVD", "ASS1", "OTC", "CBS", "GSTZ1"):
            texts.append(ax.text(xy[q, 0] + 0.012 * span[0], xy[q, 1] + 0.012 * span[1], name, fontsize=5, ha="left", va="bottom",
                                 fontweight="bold" if name == "PAH" else "normal", zorder=3, color=ST.TEXT))
            anchors.append(xy[q])
    ST.repel(ax, texts, anchors=anchors, leader_min_px=6)
    ax.set_title(f"defect similarity: {len(idx)} unique signatures,\nk = {k} nearest neighbours on the residual", fontweight="normal")


def panel_pku(ax, D: dict) -> None:
    at = D["at"]
    col = {m: a for a, m in enumerate(at.marker_mets)}
    i = D["named"]["PAH"]
    y = 0
    ticks, labels = [], []
    for gname, mets in PKU_GROUPS:
        mets = [m for m in mets if m in col]
        for m in mets:
            a = col[m]
            ax.plot([at.h[i, a], at.d[i, a]], [y, y], color="#c8c8c8", lw=1.2, zorder=1)
            ax.scatter([at.h[i, a]], [y], s=9, color=ST.SERIES[0], zorder=2, lw=0)
            ax.scatter([at.d[i, a]], [y], s=9, color=ST.SERIES[1], zorder=2, lw=0)
            ticks.append(y)
            labels.append(MET_NAME.get(m, m))
            y -= 1
        ax.text(1.02, y + len(mets) / 2 + 0.5, gname, fontsize=5, va="center", color=ST.TEXT_SECONDARY, transform=ax.get_yaxis_transform())
        y -= 0.6
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=4.8)
    ax.set_xlim(-0.05, 1.05)
    ax.set_xlabel("maximal secretion / wild type")
    ax.legend(handles=ST.legend_handles([("healthy arm h (PAH ≥ 75 % of max)", ST.SERIES[0]), ("PKU arm d (PAH closed)", ST.SERIES[1])]),
              loc="lower left", bbox_to_anchor=(0, 1.0), ncol=1, fontsize=5)


def panel_lookalikes(ax, D: dict) -> None:
    at = D["at"]
    col = {m: a for a, m in enumerate(at.marker_mets)}
    genes = ["PAH", "QDPR", "PCBD1", "GCH1", "PTS", "SPR"]
    mets = [m for m in ["phe_L_e", "phpyr_e", "tyr_L_e", "thbpt_e", "dhbpt_e", "CE2705_e", "HC01361_e"] if m in col]
    M_ = np.array([[at.s[D["named"][gname], col[m]] for m in mets] for gname in genes])
    ax.imshow(M_, cmap=ST.DIVERGING, vmin=-1, vmax=1, aspect="auto")
    for r in range(M_.shape[0]):
        for c_ in range(M_.shape[1]):
            v = M_[r, c_]
            ax.text(c_, r, f"{v:+.2f}" if abs(v) >= 0.005 else "0", ha="center", va="center", fontsize=4.6,
                    color="white" if abs(v) > 0.6 else ST.TEXT)
    ax.set_xticks(range(len(mets)))
    ax.set_xticklabels([MET_NAME.get(m, m) for m in mets], rotation=35, ha="right", fontsize=5)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=5)
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_title("shift s on the discriminating markers", fontweight="normal")


def make(run: Path, out: Path, journal: str = "nature") -> None:
    J = ST.setup(journal)
    D = data(run)
    inputs = [run / "atlas_redhuman.npz", run / "splits.json", run / "network_redhuman.json"]
    W = ST.mm(J["double"])
    fig = plt.figure(figsize=(W, ST.mm(205)))
    gs = GridSpec(3, 3, figure=fig, height_ratios=[1.25, 0.8, 0.8], width_ratios=[1, 1, 1.05], hspace=0.55, wspace=0.62)
    panel_heatmap(fig, gs[0, :2], D)
    a1, a3 = fig.axes[1], fig.axes[3]
    ax_sim = fig.add_subplot(gs[0, 2]); panel_similarity(ax_sim, D)
    ax_c = fig.add_subplot(gs[1, 0]); ax_a = fig.add_subplot(gs[1, 1]); panel_generic(ax_c, ax_a, D)
    ax_p = fig.add_subplot(gs[1:, 2]); panel_pku(ax_p, D)
    ax_l = fig.add_subplot(gs[2, :2]); panel_lookalikes(ax_l, D)
    handles = ST.legend_handles([(k, SC_COLOR[k]) for k in SUPERCLASSES])
    fig.legend(handles=handles, loc="lower center", ncol=8, bbox_to_anchor=(0.5, -0.01), fontsize=5, title="metabolic class of the defect's reactions", title_fontsize=5)
    ST.place_letters(fig, [([a1, a3], "a"), (ax_sim, "c"), (ax_c, "b"), (ax_p, "d"), (ax_l, "e")])
    ST.save(fig, out, "Fig2", inputs, "exact defect atlas (assembled)", assembled=True)
    # individual panels
    f = plt.figure(figsize=(ST.mm(120), ST.mm(95))); g2 = GridSpec(1, 1, figure=f); panel_heatmap(f, g2[0], D); ST.save(f, out / "panels", "Fig2a_atlas_heatmap", inputs)
    f, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(120), ST.mm(50))); panel_generic(a, b, D); ST.save(f, out / "panels", "Fig2b_generic_profile", inputs)
    f, a = plt.subplots(figsize=(ST.mm(89), ST.mm(85))); panel_similarity(a, D); ST.save(f, out / "panels", "Fig2c_defect_similarity", inputs)
    f, a = plt.subplots(figsize=(ST.mm(70), ST.mm(85))); panel_pku(a, D); ST.save(f, out / "panels", "Fig2d_pku_signature", inputs)
    f, a = plt.subplots(figsize=(ST.mm(100), ST.mm(45))); panel_lookalikes(a, D); ST.save(f, out / "panels", "Fig2e_lookalikes", inputs)
