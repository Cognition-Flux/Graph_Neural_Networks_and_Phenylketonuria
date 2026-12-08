"""Showcase images 18-20 of the flux-free test (flux_free.py): the graph network that never sees a flux.

    uv run --no-sync python showcase_fluxfree.py [names...]
    uv run --no-sync python showcase_fluxfree.py book       # the same art without headlines, for the report
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

import showcase_fields as SF
import showcase_render as SR
from flux_free import OUT
from showcase_render import INK, INK2, canvas, full_ax, headline, log, wb

SHORT = {"phe_L[bc]": "Phe · blood", "phe_L[csf]": "Phe · CSF", "phpyr[u]": "phenylpyruvate · urine",
         "phlac[u]": "phenyllactate · urine", "pac[u]": "phenylacetate · urine",
         "pheacgln[u]": "phenylacetylglutamine · urine", "2hyoxplac[u]": "2-OH-phenylacetate · urine",
         "tyr_L[bc]": "Tyr · blood", "Brain_dopa[c]": "dopamine · brain", "Brain_srtn[c]": "serotonin · brain",
         "Brain_nrpphr[c]": "norepinephrine · brain", "5hoxindoa[csf]": "5-HIAA · CSF",
         "homoval[bc]": "homovanillate · blood", "Skin_melanin[c]": "melanin · skin"}
METHODS = [("stage1", "GNN, flux-free, pre-trained on structure", "#338ced"),
           ("scratch", "GNN, flux-free, from scratch", "#9887ef"),
           ("untrained", "untrained network: healthy − knocked-out", "#00a888"),
           ("ppr", "personalised PageRank from PAH", "#d28e05"),
           ("hops", "hop distance from PAH", "#e76624")]          # validated categorical slots, fixed order


def agg_max_met(v_met: np.ndarray, px: int) -> np.ndarray:
    """Per pixel, the largest value (0..1) of the metabolites whose links cross it."""
    import datashader as ds
    _, S, _, _ = wb()
    v = np.asarray(v_met, float)[S.row]
    keep = v > 1e-6
    if not keep.any():
        return np.zeros((px, px), np.float32)
    agg = SR.raster_lines(SR.edge_frame(v=v)[keep], px, ds.max("v"))
    return np.flipud(np.nan_to_num(agg.values.astype(np.float32)))


def paint_met_signed(up, dn, px, base):
    Au, Ad = SF.thicken(agg_max_met(up, px), px), SF.thicken(agg_max_met(dn, px), px)
    rgb = np.where((Au >= Ad)[..., None], SF._cmap(SF.WARM)(Au)[..., :3], SF._cmap(SF.COOL)(Ad)[..., :3])
    return SF.screen(base, SF.glow(SF._on_black(rgb), px))


def paint_met_seq(u, px, base, colors):
    A = SF.thicken(agg_max_met(u, px), px)
    return SF.screen(base, SF.glow(SF._on_black(SF._cmap(colors)(A)[..., :3]), px))


def rank01(x: np.ndarray, q_lo: float = 0.90, q_hi: float = 0.9995, gamma: float = 1.6) -> np.ndarray:
    """0 below the q_lo quantile, then a climb to 1 at q_hi: only the top tenth of nodes is lit."""
    lo, hi = np.quantile(x, q_lo), np.quantile(x, q_hi)
    return np.where(x > lo, 0.12 + 0.88 * np.clip((x - lo) / max(hi - lo, 1e-12), 0, 1) ** gamma, 0.0)


def mark(ax, idx, signs, labels=True, size=120):
    w = wb()[2]
    pm = w["pos_m"]
    for i, s_ in zip(idx, signs):
        c = SF.WARM_KEY if s_ > 0 else SF.COOL_KEY
        ax.scatter(*pm[i], s=size, facecolors="none", edgecolors=c, linewidths=1.6, zorder=6)
    if labels:
        g = wb()[0]
        for i, s_ in zip(idx, signs):
            p = pm[i]
            ax.annotate(SHORT.get(g.mets[i], g.mets[i]), p, xytext=(p * 1.10 if np.linalg.norm(p) > 200 else p + 60),
                        color=INK, fontsize=8.5, zorder=7, ha="left" if p[0] >= 0 else "right",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))


# ---------------------------------------------------------------- 18 two graphs, no flux

def no_flux(px: int = 2700) -> None:
    F = np.load(OUT / "final.npz")
    B = np.load(OUT / "baselines.npz")
    res = json.loads((OUT / "results.json").read_text())
    idx, sg = F["marker_idx"], F["marker_sign"]
    _, _, _, ext = wb()
    base = SF.backdrop(px)
    s = F["score"]
    a = np.abs(s)
    u = rank01(a, 0.985, 0.9998, 1.8)
    left = paint_met_seq(rank01(B["untrained_norm"], 0.985, 0.9998, 1.8), px, base, SF.VIOLET)
    right = paint_met_signed(np.where(s > 0, u, 0.0), np.where(s < 0, u, 0.0), px, base)
    fig = canvas(20, 11.6)
    for c, (rgb, lab, sub) in enumerate(((left, "Before training: the graphs alone",
                                          "where the state of each molecule moves when the PAH links are deleted"),
                                         (right, "After training on the known signals",
                                          "the network's direction for each molecule: warm, up · cool, down"))):
        ax = full_ax(fig, (0.01 + c * 0.495, 0.0, 0.485, 0.86))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        mark(ax, idx, sg, labels=False, size=90)
        ax.text(ext[0] * 0.98, ext[2] * 0.9, lab, color=INK, fontsize=21, fontweight="bold", va="bottom")
        ax.text(ext[0] * 0.98, ext[2] * 0.985, sub, color=INK2, fontsize=11.5, va="bottom")
    headline(fig, "No flux, no solver: a graph network compares a healthy body with one missing PAH",
             "Inputs: only who reacts with whom (60,436 molecules, 85,662 reactions), molecular chemistry and reaction "
             "class. The network reads both graphs with shared weights and scores only their difference.\n"
             f"Supervision: the direction of {len(idx)} known signals of phenylketonuria (rings: orange, rises; "
             "blue, falls; most sit in blood, urine and CSF at the centre). Only the top 1.5 % of molecules is lit.", size=24)
    SF.save(fig, "18_no_flux_two_graphs")


# ---------------------------------------------------------------- 19 what the network looked at

def explainer(px: int = 2400, small_px: int = 900) -> None:
    F = np.load(OUT / "final.npz")
    res = json.loads((OUT / "results.json").read_text())
    g, _, w, ext = wb()
    base = SF.backdrop(px)
    big = SF.paint_seq(rank01(F["sal_all"], 0.95, 0.9998, 1.4), px, base, SF.AQUA)
    fig = canvas(24, 12.6)
    ax = full_ax(fig, (0.0, 0.0, 0.52, 0.86))
    ax.imshow(big, extent=ext, interpolation="lanczos")
    SF.rings(ax, F["pah_rxns"], np.ones(g.n_rxns), 120, 1.1)
    ax.text(ext[0] * 0.98, ext[2] * 0.93, "all 14 signals together", color=INK, fontsize=19, fontweight="bold", va="bottom")
    names = [k[4:] for k in F.files if k.startswith("sal_") and k != "sal_all"]
    sb = SF.backdrop(small_px)
    for k, nm in enumerate(names[:6]):
        r, c = divmod(k, 3)
        a2 = full_ax(fig, (0.53 + c * 0.157, 0.43 - r * 0.42, 0.155, 0.41))
        a2.imshow(SF.paint_seq(rank01(F[f"sal_{nm}"], 0.95, 0.9998, 1.4), small_px, sb, SF.AQUA), extent=ext,
                  interpolation="lanczos")
        i = g.mets.index(nm)
        a2.scatter(*w["pos_m"][i], s=60, facecolors="none", edgecolors=INK, linewidths=1.0, zorder=6)
        a2.text(ext[0] * 0.95, ext[3] * 0.95, SHORT.get(nm, nm), color=INK, fontsize=11.5, fontweight="bold", va="top")
    headline(fig, "What the flux-free network looks at",
             "Explainer: for every one of the 85,662 reactions, how much the network's answer depends on it (gradient × "
             "input, after the first message-passing layer).\nBright: the reactions the network relies on. White rings: the "
             f"deleted PAH reactions; small panels: one signal each. Agreement with plain hop distance: Spearman "
             f"{res['explainer_vs_hops_spearman']:.2f}.", size=24)
    SF.save(fig, "19_what_the_flux_free_network_looks_at")


# ---------------------------------------------------------------- 20 the scoreboard

def scoreboard() -> None:
    import matplotlib.pyplot as plt
    res = json.loads((OUT / "results.json").read_text())
    B = {b["node"]: b for b in res["baselines"]}
    runs = {k: {r["node"]: r for r in v} for k, v in res["runs"].items()}
    ms = res["markers"]
    val = {"stage1": [runs["stage1"][m["node"]]["pct"] for m in ms],
           "scratch": [runs["scratch"][m["node"]]["pct"] for m in ms],
           "untrained": [B[m["node"]]["pct_untrained"] for m in ms],
           "ppr": [B[m["node"]]["pct_ppr"] for m in ms], "hops": [B[m["node"]]["pct_hops"] for m in ms]}
    fig = canvas(20, 11.5)
    ax = fig.add_axes((0.24, 0.16, 0.6, 0.66))
    ax.set_facecolor(SR.BG)
    y = np.arange(len(ms))[::-1]
    for yy in y:
        ax.axhline(yy, color="#141824", lw=0.8, zorder=0)
    off = np.linspace(-0.28, 0.28, len(METHODS))
    for (key, lab, col), o in zip(METHODS, off):
        ax.scatter(val[key], y + o, s=70, color=col, edgecolors=SR.BG, linewidths=1.6, zorder=3, label=lab)
    ax.set_yticks(y, [SHORT[m["node"]] + ("  ↑" if m["sign"] > 0 else "  ↓") for m in ms], color=INK, fontsize=11)
    ax.set_xlim(0, 1.01)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 0.9, 1.0], ["0", "25 %", "50 %", "75 %", "90 %", "top"], color=INK2, fontsize=10)
    ax.axvline(0.5, color="#3a3f4d", lw=0.8, ls=(0, (3, 3)))
    ax.text(0.5, y[0] + 0.85, "chance", color=INK2, fontsize=9.5, ha="center")
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.tick_params(length=0)
    ax.set_xlabel("rank of the held-out signal among all 60,436 molecules (right: ranked first)", color=INK2, fontsize=11)
    ax.text(1.03, y[0] + 0.85, "network: direction", color=INK2, fontsize=9.5, transform=ax.get_yaxis_transform(),
            clip_on=False)
    for k, m in enumerate(ms):
        ok = runs["stage1"][m["node"]]["sign_ok"]
        ax.text(1.03, y[k], "right" if ok else "wrong", color=INK if ok else INK2, fontsize=10, va="center",
                transform=ax.get_yaxis_transform(), clip_on=False)
    med = {k: float(np.median(v)) for k, v in val.items()}
    n_ok = sum(r["sign_ok"] for r in runs["stage1"].values())
    side_ok = sum(b["side_ok"] for b in B.values())
    leg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False, fontsize=10.5,
                    handletextpad=0.3, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(INK2)
    headline(fig, "Fourteen known signals of phenylketonuria, each hidden from the network and then looked for",
             "Each signal is held out with its molecule, the flux-free network is trained on the others, and the "
             "hidden one is ranked among every molecule of the body.\n"
             f"Median rank: network {med['stage1']:.2f} (from scratch {med['scratch']:.2f}), untrained difference "
             f"{med['untrained']:.2f}, PageRank {med['ppr']:.2f}, hop distance {med['hops']:.2f}. "
             f"Direction right: network {n_ok} of {len(ms)}, substrate-side rule {side_ok} of {len(ms)}.", size=24)
    SF.save(fig, "20_fourteen_signals_hidden_and_found")


ALL = {"no_flux": no_flux, "explainer": explainer, "scoreboard": scoreboard}


def book_art() -> None:
    import showcase_fields_book as FB
    FB.NAMES.update({"18_no_flux_two_graphs": "noflux.jpg", "19_what_the_flux_free_network_looks_at": "noflux-explainer.jpg",
                     "20_fourteen_signals_hidden_and_found": "noflux-scoreboard.jpg"})
    global headline
    SF.save = FB._save_cropped
    headline = lambda *a, **k: None  # noqa: E731
    no_flux(px=1900)
    explainer(px=1700, small_px=700)
    scoreboard()


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "book":
        book_art()
    else:
        for n in args or list(ALL):
            t = time.time()
            ALL[n]()
            log(f"{n}: {time.time() - t:.0f}s")
