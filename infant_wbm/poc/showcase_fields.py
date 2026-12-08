"""Showcase images of the deviation-field run (pah_fields.py), numbered 10 onwards so they sit next to the first set.
Same dress as showcase_render.py: dark canvas, every incidence drawn, real data only.

    uv run --no-sync python showcase_fields.py compute            # GPU: the trained field network, layer by layer
    uv run --no-sync python showcase_fields.py render [names...]  # the images (figures/showcase/)
    uv run --no-sync python showcase_fields.py book               # the same art without headlines, for the report
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

import showcase_render as SR
from pah_fields import OUT, RESP, tf
from pah_fields_train import blood_exchanges, load_fields, reference
from showcase_render import BG, DIV, FIRE, ICE, INK, INK2, bloom, blend_max, canvas, full_ax, headline, log, save, wb

GENE_NOTE = {"PAH": "phenylalanine hydroxylase", "PCBD1": "pterin recycling", "IVD": "leucine breakdown",
             "MCCC1": "leucine breakdown", "ACADM": "fat oxidation", "GCDH": "lysine breakdown",
             "OAT": "ornithine", "DDC": "dopamine synthesis", "AUH": "leucine breakdown", "DPYS": "pyrimidines",
             "ACADL": "fat oxidation", "UGDH": "sugar acids", "SOD2": "superoxide", "GBE1": "glycogen",
             "ETFDH": "electron transfer", "HMGCS2": "ketone bodies"}
CARRIER = {"tyr_L": ("tyrosine", "#338ced"), "phe_L": ("phenylalanine", "#e76624"), "o2": ("oxygen", "#00a888"),
           "dopa": ("dopamine", "#d28e05"), "acetone": ("acetone", "#e24d8b"), "lac_L": ("lactate", "#0aac23"),
           "phpyr": ("phenylpyruvate", "#9887ef"), "h2o2": ("hydrogen peroxide", "#eb6263")}   # validated order


legend_systems = SR.legend_systems


def fields() -> dict[str, dict]:
    out = {f["name"].replace("_open", ""): f for f in load_fields()}
    out.update({f["name"].replace("_open", ""): f for f in load_fields(sub="fields_unseen")})
    return out


# ---------------------------------------------------------------- the colour language of this set
# Exact change of flux: two hues that never mix. WARM = the reaction speeds up, COOL = it slows down; the page colour
# is the neutral midpoint. Exact flux size: AQUA. The network's own internal numbers: VIOLET. Every ramp runs from the
# page colour to a light, still clearly coloured tip with rising lightness: brightness reads as "more" and the hue is
# never lost at the top. White appears only as the glow of the very strongest strokes.
WARM = [BG, "#3a1203", "#7d2a07", "#c24a0b", "#f0771a", "#ff9d2e", "#ffc24d", "#ffd978"]
COOL = [BG, "#041c3d", "#08407a", "#0e68bd", "#2190e8", "#45b0ff", "#74caff", "#a3e0ff"]
AQUA = [BG, "#042a25", "#07665b", "#0a9a86", "#1fc7a8", "#5fe6c9", "#a6f7e3"]
VIOLET = [BG, "#22104a", "#4a1a8c", "#7a2bc4", "#a154ec", "#c48cff", "#e2c4ff"]
WARM_KEY, COOL_KEY = "#f0771a", "#2190e8"


def _cmap(colors):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("c", colors)


def backdrop(px: int) -> np.ndarray:
    """The whole network as a quiet neutral ground: present, never competing with the signal."""
    import datashader as ds
    import datashader.transfer_functions as tf
    agg = SR.raster_lines(SR.edge_frame(), px, ds.count())
    return SR._on_bg(SR._rgba(tf.shade(agg, cmap=["#06070c", "#151925"], how="eq_hist", min_alpha=255)))


def agg_max(v_rxn: np.ndarray, px: int) -> np.ndarray:
    """Per pixel, the largest value (0..1) of the reactions whose links cross it."""
    import datashader as ds
    _, S, _, _ = wb()
    v = np.asarray(v_rxn, float)[S.col]
    keep = v > 1e-6
    if not keep.any():
        return np.zeros((px, px), np.float32)
    agg = SR.raster_lines(SR.edge_frame(v=v)[keep], px, ds.max("v"))
    return np.flipud(np.nan_to_num(agg.values.astype(np.float32)))


def thicken(A: np.ndarray, px: int, tiers=((0.5, 1), (0.72, 2), (0.9, 3))) -> np.ndarray:
    """Stronger values are drawn with a wider stroke, so the few large changes stand out from the many small ones."""
    from scipy.ndimage import maximum_filter
    k = max(1, round(px / 1500))
    out = A.copy()
    for t, m in tiers:
        out = np.maximum(out, maximum_filter(np.where(A >= t, A, 0.0), size=2 * m * k + 1))
    return out


def glow(sig: np.ndarray, px: int, gains=(0.45, 0.4, 0.3)) -> np.ndarray:
    """Soft halo from the signal alone (the backdrop does not glow); the widest halo comes from the highlights."""
    from scipy.ndimage import gaussian_filter
    hi = sig * (sig.max(-1, keepdims=True) > 0.8)
    out = sig.copy()
    for src, s_, g_ in ((sig, px / 1500, gains[0]), (sig, px / 420, gains[1]), (hi, px / 130, gains[2])):
        out += g_ * np.dstack([gaussian_filter(src[..., c], s_) for c in range(3)])
    return np.clip(out, 0, 1)


def screen(base: np.ndarray, sig: np.ndarray) -> np.ndarray:
    return 1 - (1 - base) * (1 - sig)


def _on_black(rgb: np.ndarray) -> np.ndarray:
    from matplotlib.colors import to_rgb
    return np.clip(rgb - np.array(to_rgb(BG)), 0, 1)


def paint_signed(up: np.ndarray, dn: np.ndarray, px: int, base: np.ndarray) -> np.ndarray:
    """Two-hue picture: in each pixel the stronger side wins, so warm and cool never blend into a third colour."""
    Au, Ad = thicken(agg_max(up, px), px), thicken(agg_max(dn, px), px)
    rgb = np.where((Au >= Ad)[..., None], _cmap(WARM)(Au)[..., :3], _cmap(COOL)(Ad)[..., :3])
    return screen(base, glow(_on_black(rgb), px))


def paint_seq(u: np.ndarray, px: int, base: np.ndarray, colors) -> np.ndarray:
    A = thicken(agg_max(u, px), px)
    return screen(base, glow(_on_black(_cmap(colors)(A)[..., :3]), px))


def level(a: np.ndarray, top: float, floor: float = RESP, gamma: float = 1.25, low: float = 0.16) -> np.ndarray:
    """Brightness 0..1 of a change of size a: zero below the response threshold, then a logarithmic climb to `top`,
    bent by `gamma` so that mid-sized changes stay dim and the largest ones reach the bright end."""
    u = np.clip((np.log10(np.maximum(a, 1e-30)) - np.log10(floor)) / (np.log10(top) - np.log10(floor)), 0, 1) ** gamma
    return np.where(a >= floor, low + (1 - low) * u, 0.0)


def speed_split(delta: np.ndarray, v_ref: np.ndarray, top: float | None = None, gamma: float = 1.25,
                linear: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """(speeds up, slows down) brightness of every reaction; only reactions that respond are lit."""
    a = np.abs(delta)
    resp = a >= RESP
    top = top or float(np.quantile(a[resp], 0.999))
    u = np.where(resp, 0.1 + 0.9 * np.clip(a / top, 0, 1) ** gamma, 0.0) if linear else level(a, top, gamma=gamma)
    faster = np.abs(v_ref + delta) >= np.abs(v_ref)
    return np.where(faster, u, 0.0), np.where(~faster, u, 0.0)


def storm(delta: np.ndarray, v_ref: np.ndarray, px: int, base: np.ndarray | None = None, top: float | None = None,
          gamma: float = 1.25, linear: bool = False) -> np.ndarray:
    up, dn = speed_split(delta, v_ref, top, gamma, linear)
    return paint_signed(up, dn, px, backdrop(px) if base is None else base)


def rings(ax, R: np.ndarray, v_ref: np.ndarray, size: float = 90, lw: float = 0.9) -> None:
    w = wb()[2]
    act = R[np.abs(v_ref[R]) > 1e-3]
    ax.scatter(*w["pos_r"][act].T, s=size, facecolors="none", edgecolors=INK, linewidths=lw, zorder=5)


def key_fire_ice(fig, x: float, y: float, size: float = 10) -> None:
    fig.text(x, y, "●", color=WARM_KEY, fontsize=size * 1.35, va="center")
    fig.text(x + 0.013, y, "reaction speeds up", color=INK2, fontsize=size, va="center")
    fig.text(x + 0.16, y, "●", color=COOL_KEY, fontsize=size * 1.35, va="center")
    fig.text(x + 0.173, y, "reaction slows down", color=INK2, fontsize=size, va="center")
    fig.text(x + 0.33, y, "○", color=INK, fontsize=size * 1.35, va="center")
    fig.text(x + 0.343, y, "the closed enzyme", color=INK2, fontsize=size, va="center")
    fig.text(x + 0.50, y, "brighter and wider: a larger change · dark: no response", color=INK2, fontsize=size, va="center")


# ---------------------------------------------------------------- 10 the exact storm of one closed enzyme

def pah_storm(px: int = 5200) -> None:
    v_ref, _, _ = reference()
    f = fields()["PAH_r0"]
    g, _, _, ext = wb()
    rgb = storm(f["delta"], v_ref, px)
    n_resp = int((np.abs(f["delta"]) >= RESP).sum())
    fig = canvas(15, 15)
    ax = full_ax(fig, (0.06, 0.03, 0.88, 0.88))
    ax.imshow(rgb, extent=ext, interpolation="lanczos")
    lim = ext[1] * 1.13
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    SR.organ_labels(ax, 10)
    rings(ax, f["R"], v_ref, 160, 1.1)
    headline(fig, "One enzyme closes. A whole body answers.",
             f"Phenylalanine hydroxylase is switched off in the infant whole-body network and the exact solver finds the "
             f"smallest rerouting that keeps the body running:\n{n_resp:,} of {g.n_rxns:,} reactions change. One quadratic "
             "program over 62,866 constraints. Only reactions that respond are lit.", size=29)
    key_fire_ice(fig, 0.035, 0.022)
    save(fig, "10_one_enzyme_closes_a_whole_body_answers", dpi=320)


# ---------------------------------------------------------------- 11 the dose ladder

def dose_ladder(px: int = 1500) -> None:
    v_ref, _, _ = reference()
    F = fields()
    steps = [("PAH_r0.5", "50 % activity", "half of normal"), ("PAH_r0.289", "28.9 %", "mild hyperphenylalaninaemia"),
             ("PAH_r0.116", "11.6 %", "mild PKU"), ("PAH_r0.02", "2 %", "near-classic"), ("PAH_r0", "0 %", "classic PKU")]
    _, _, _, ext = wb()
    base = backdrop(px)
    a0 = np.abs(F["PAH_r0"]["delta"])
    top = float(np.quantile(a0[a0 >= RESP], 0.998))                 # one absolute scale for the five bodies
    full = float(np.linalg.norm(F["PAH_r0"]["delta"]))
    fig = canvas(25, 7.5)
    for k, (name, big, small) in enumerate(steps):
        d = F[name]["delta"]
        rgb = storm(d, v_ref, px, base, top=top, gamma=0.62, linear=True)
        x0 = 0.004 + k * 0.1992
        ax = full_ax(fig, (x0, 0.185, 0.196, 0.655))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        rings(ax, F[name]["R"], v_ref, 40, 0.7)
        size = float(np.linalg.norm(d))
        m = fig.add_axes((x0 + 0.008, 0.158, 0.18, 0.012))          # the meter: size of the field, same scale for all
        m.set_axis_off()
        m.barh(0, 1, color="#1b1f2c", height=1)
        m.barh(0, size / full, color=WARM_KEY, height=1)
        m.set_xlim(0, 1)
        fig.text(x0 + 0.008, 0.088, big, color=INK, fontsize=21, fontweight="bold", va="bottom")
        fig.text(x0 + 0.188, 0.094, f"field size {size:.2f}", color=INK, fontsize=11, va="bottom", ha="right")
        fig.text(x0 + 0.008, 0.045, f"{small} · {int((np.abs(d) >= RESP).sum()):,} reactions respond", color=INK2,
                 fontsize=10.5, va="bottom")
    headline(fig, "Less enzyme, wider storm: five exact bodies from half activity to none",
             "The same infant, solved five times with phenylalanine hydroxylase turned down step by step. One brightness "
             "scale for all five: the storm brightens as the enzyme fades.", size=24)
    save(fig, "11_less_enzyme_wider_storm", dpi=300)


# ---------------------------------------------------------------- 12 sixteen closed enzymes

def sixteen(px: int = 1150, cols: int = 4) -> None:
    v_ref, _, _ = reference()
    F = fields()
    names = ["PAH_r0", "PCBD1_r0", "DDC_r0", "IVD_r0", "MCCC1_r0", "AUH_r0", "GCDH_r0", "OAT_r0",
             "ACADM_r0", "ACADL_r0", "ETFDH_r0", "HMGCS2_r0", "GBE1_r0", "UGDH_r0", "DPYS_r0", "SOD2_r0"]
    names = [n for n in names if n in F]
    rows = int(np.ceil(len(names) / cols))
    _, _, _, ext = wb()
    base = backdrop(px)
    cell, head = 5.0, 2.2
    Wd, Ht = cell * cols, cell * rows + head
    fig = canvas(Wd, Ht)
    for k, name in enumerate(names):
        f = F[name]
        rgb = storm(f["delta"], v_ref, px, base)                          # each body on its own scale
        r, c = divmod(k, cols)
        ax = full_ax(fig, ((c + 0.01) / cols, (rows - 1 - r + 0.01) * cell / Ht, 0.98 / cols, 0.98 * cell / Ht))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        gene = name.split("_")[0]
        ax.text(ext[0] * 0.97, ext[3] * 0.95, gene, color=INK, fontsize=19, fontweight="bold", va="top")
        ax.text(ext[0] * 0.97, ext[2] * 0.95, f"{GENE_NOTE.get(gene, '')}\n{int((np.abs(f['delta']) >= RESP).sum()):,} "
                "reactions respond", color=INK2, fontsize=9.5, va="bottom", linespacing=1.4)
    headline(fig, f"{len(names)} enzymes closed one at a time, {len(names)} different bodies",
             "Each wheel is the exact answer of one quadratic program: how all 85,662 reactions of the infant move when "
             "a single enzyme is switched off.\nNo two disorders travel the same way through the body.", size=27)
    key_fire_ice(fig, 0.60, 1 - 0.95 / Ht, 9.5)
    save(fig, "12_sixteen_enzymes_sixteen_bodies", dpi=300)


# ---------------------------------------------------------------- 13 the solver's field and the network's reading

def solver_and_network(px: int = 2600) -> None:
    v_ref, _, _ = reference()
    f = fields()["PAH_r0"]
    P = np.load(OUT / "pred.npz", allow_pickle=True)
    k = list(P["names"]).index("PAH_r0_open")
    y_net = P["pred"][:, k].astype(float)
    y_exact = tf(f["delta"]).astype(float)
    steps = json.loads((OUT / "scores.json").read_text())["steps"]
    _, _, _, ext = wb()
    base = backdrop(px)

    def paint(y):                                                   # the same scale and threshold for both readings
        u = np.where(np.abs(y) >= 0.26, 0.16 + 0.84 * np.clip((np.abs(y) - 0.26) / 0.62, 0, 1) ** 1.25, 0.0)
        return paint_signed(np.where(y > 0, u, 0.0), np.where(y < 0, u, 0.0), px, base)

    fig = canvas(20, 11.4)
    for c, (y, lab, sub) in enumerate(((y_exact, "The exact solver", "one quadratic program, 142 seconds on a processor"),
                                       (y_net, "The graph neural network",
                                        f"one forward pass after {steps:,} training steps on the whole body"))):
        ax = full_ax(fig, (0.01 + c * 0.495, 0.0, 0.485, 0.85))
        ax.imshow(paint(y), extent=ext, interpolation="lanczos")
        rings(ax, f["R"], v_ref, 90, 0.9)
        ax.text(ext[0] * 0.98, ext[2] * 0.9, lab, color=INK, fontsize=22, fontweight="bold", va="bottom")
        ax.text(ext[0] * 0.98, ext[2] * 0.985, sub, color=INK2, fontsize=11.5, va="bottom")
    headline(fig, "Two readings of the same body: phenylalanine hydroxylase closed",
             "Left, the solver's exact change of every reaction. Right, the change the 12-layer graph neural network "
             "writes for the same 85,662 reactions. Only reactions that respond are lit. Warm: flux rises. Cool: flux falls.", size=25)
    save(fig, "13_two_readings_of_the_same_body", dpi=300)


# ---------------------------------------------------------------- 14 what the blood carries

def blood_traffic(px: int = 3200) -> None:
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_rgb
    v_ref, rxns, organs = reference()
    f = fields()["PAH_r0"]
    d = f["delta"]
    _, _, w, ext = wb()
    ex = blood_exchanges(rxns, organs)
    centre = {str(o): c for o, c in zip(w["organs"], w["centres"])}
    radius = {str(o): r for o, r in zip(w["organs"], w["radii"])}
    fig = canvas(15, 15)
    ax = full_ax(fig, (0.06, 0.03, 0.88, 0.88))
    ax.imshow(backdrop(px), extent=ext, interpolation="lanczos")
    lim = ext[1] * 1.13
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    SR.organ_labels(ax, 10)
    top = max(abs(d[i]) for m in CARRIER if m in ex for i in ex[m])
    t = np.linspace(0, 1, 90)
    n_lines = 0
    for mi, (m, (label, col)) in enumerate(CARRIER.items()):
        if m not in ex:
            continue
        rgb = np.array(to_rgb(col))
        for i in ex[m]:
            o = str(organs[i])
            if o not in centre or abs(d[i]) < 2e-3:
                continue
            c = np.asarray(centre[o], float)
            u = c / np.linalg.norm(c)
            start = c - u * radius[o] * 0.55                    # inside the organ
            end = u * float(w["r_hub"]) * 0.35                  # inside the blood compartment
            perp = np.array([-u[1], u[0]])
            bend = (mi - (len(CARRIER) - 1) / 2) * 0.055 * np.linalg.norm(start - end)
            ctrl = (start + end) / 2 + perp * bend
            pts = ((1 - t) ** 2)[:, None] * start + (2 * (1 - t) * t)[:, None] * ctrl + (t ** 2)[:, None] * end
            if d[i] < 0:                                        # the organ takes more from blood: the comet flies outwards
                pts = pts[::-1]
            seg = np.stack([pts[:-1], pts[1:]], 1)
            ramp = np.linspace(0.04, 1.0, len(seg)) ** 1.6      # bright at the destination
            lw = 0.9 + 9.0 * np.sqrt(abs(d[i]) / top)
            for width, a in ((lw * 4.2, 0.10), (lw * 2.1, 0.24), (lw, 1.0)):
                ax.add_collection(LineCollection(seg, colors=[(*rgb, a * r_) for r_ in ramp], linewidths=width,
                                                 capstyle="round", zorder=6))
            ax.scatter(*pts[-1], s=(lw * 2.4) ** 2, color=col, zorder=7, linewidths=0)
            n_lines += 1
    ax.text(0, 0, "blood", color=INK, fontsize=13, ha="center", va="center", fontweight="bold", zorder=8)
    headline(fig, "What the blood carries when one enzyme closes",
             f"Every comet is an exact change in the traffic between an organ and the blood after phenylalanine "
             f"hydroxylase is closed ({n_lines} of them, eight molecules).\nA comet flies towards the side that receives "
             "more; its width is the size of the change.", size=28)
    legend_carriers(fig)
    save(fig, "14_what_the_blood_carries", dpi=320)


def legend_carriers(fig) -> None:
    xs = np.linspace(0.035, 0.84, len(CARRIER))
    for x, (m, (label, col)) in zip(xs, CARRIER.items()):
        fig.text(x, 0.022, "●", color=col, fontsize=13, va="center")
        fig.text(x + 0.013, 0.022, label, color=INK2, fontsize=9.5, va="center")


# ---------------------------------------------------------------- 15 the trained field network, layer by layer

def compute() -> None:
    import torch
    from pku_poc.train.common import torch_graph
    from pah_fields_train import make_cond, make_net, static_features, wb_graph
    v_ref, _, _ = reference()
    f = next(x for x in load_fields() if x["name"] == "PAH_r0_open")
    g, _ = wb_graph()
    static = static_features(v_ref)
    net, device = make_net(static.shape[1] + 2)
    net.load_state_dict(torch.load(OUT / "fieldnet.pt", map_location=device)["net"])
    net.eval()
    tg = torch_graph(g, device=device)
    with torch.no_grad(), torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        cond, extra = make_cond([f, dict(f, r=1.0)], g.n_rxns, device, v_ref, static)
        _, hs = net(tg, cond, extra, hidden=True)
    wave = []
    for h in hs:
        d = h[:, 0].float() - h[:, 1].float()
        d = d - d.median(0, keepdim=True).values
        wave.append(d.norm(dim=-1).cpu().numpy())
    np.savez(OUT / "wave_fieldnet.npz", wave=np.stack(wave).astype(np.float32), rxns=f["R"],
             params=int(sum(p.numel() for p in net.parameters())))
    log(f"wave of the trained field network: {np.stack(wave).shape}")


def wave_trained(px: int = 1500) -> None:
    z = np.load(OUT / "wave_fieldnet.npz")
    wv, rx = z["wave"], z["rxns"]
    v_ref, _, _ = reference()
    rx = rx[np.abs(v_ref[rx]) > 1e-3]
    base = backdrop(px)
    _, _, w, ext = wb()
    fig = canvas(20, 15.9)
    for k, li in enumerate(range(1, 13)):
        med, top = float(np.median(wv[li])), float(np.quantile(wv[li], 0.9995))
        u = np.clip((wv[li] - med) / max(top - med, 1e-9), 0, 1) ** 1.9
        rgb = paint_seq(np.where(u > 0.02, u, 0.0), px, base, VIOLET)
        r, c = divmod(k, 4)
        ax = full_ax(fig, (0.02 + c * 0.243, 0.598 - r * 0.293, 0.232, 0.292))
        ax.imshow(rgb, extent=ext, interpolation="lanczos")
        ax.text(ext[0] * 0.97, ext[3] * 0.93, f"layer {li}", color=INK, fontsize=15, fontweight="bold", va="top")
        if li == 1:
            ax.scatter(*w["pos_r"][rx].T, s=60, facecolors="none", edgecolors=INK, linewidths=0.7)
    headline(fig, "After training on the whole body: the defect, layer by layer",
             f"The graph neural network fine-tuned on exact whole-body fields ({int(z['params']):,} parameters), with "
             "phenylalanine hydroxylase closed. Each panel is one message-passing layer: brightness is how far each\n"
             "reaction's state has moved from the healthy body, beyond the shift all nodes share. "
             "85,662 reactions · 12 layers · 64 channels.", size=25)
    save(fig, "15_the_trained_network_layer_by_layer", dpi=300)


# ---------------------------------------------------------------- 16 1.7 million exact numbers

def field_matrix(width: int = 5400, band: int = 150) -> np.ndarray:
    from matplotlib.colors import LinearSegmentedColormap, to_rgb
    from pku_poc.figures.style import ORGAN_SYSTEM, ORGAN_SYSTEMS
    _, _, organs = reference()
    F = fields()
    order_names = ["PAH_r0.5", "PAH_r0.289", "PAH_r0.116", "PAH_r0.02", "PAH_r0", "PCBD1_r0", "DDC_r0", "IVD_r0",
                   "MCCC1_r0", "AUH_r0", "GCDH_r0", "OAT_r0", "ACADM_r0", "ACADL_r0", "ETFDH_r0", "HMGCS2_r0", "GBE1_r0",
                   "UGDH_r0", "DPYS_r0", "SOD2_r0"]
    order_names = [n for n in order_names if n in F]
    sys_order = list(ORGAN_SYSTEMS) + ["Hub"]
    sys_r = np.array([ORGAN_SYSTEM.get(o, "Hub") if o else "Hub" for o in organs])
    org_rank = {o: i for i, o in enumerate(sorted(set(organs)))}
    key = np.array([sys_order.index(s) * 100 + org_rank[o] for s, o in zip(sys_r, organs)])
    col = np.argsort(key, kind="stable")
    n = len(col)
    per = int(np.ceil(n / width))
    pad = per * width - n
    warm, cool = _cmap(WARM), _cmap(COOL)
    rows = []
    for name in order_names:
        d = F[name]["delta"]
        a_ = np.abs(d)
        u = level(a_, float(np.quantile(a_[a_ >= RESP], 0.995)), gamma=1.35) * np.sign(d)
        y = np.r_[u[col], np.zeros(pad)].reshape(width, per)
        pick = np.abs(y).argmax(1)                                   # the strongest reaction of each bin
        v = y[np.arange(width), pick]
        img = np.where((v >= 0)[:, None], warm(np.abs(v))[:, :3], cool(np.abs(v))[:, :3])
        rows.append(np.repeat(img[None], band, 0))
        rows.append(np.tile(np.array(to_rgb(BG)), (14, width, 1)))
    strip = np.array([to_rgb({**SR.SYS, "Hub": SR.HUB}[s]) for s in np.r_[sys_r[col], ["Hub"] * pad].reshape(width, per)[:, 0]])
    img = np.vstack([np.repeat(strip[None], 26, 0), np.tile(np.array(to_rgb(BG)), (14, width, 1))] + rows[:-1])
    return img, order_names


def matrix() -> None:
    img, names = field_matrix()
    F = fields()
    n_num = len(names) * 85662
    fig = canvas(20, 13.2)
    ax = full_ax(fig, (0.085, 0.045, 0.905, 0.80))
    ax.imshow(img, aspect="auto", interpolation="lanczos")
    H = img.shape[0]
    for k, name in enumerate(names):
        y = 40 + k * 164 + 75
        gene, r = name.split("_r")
        lab = gene if float(r) == 0 else f"{gene} {100 * float(r):g} %"
        fig.text(0.08, 0.045 + 0.80 * (1 - y / H), lab, color=INK if gene == "PAH" else INK2, fontsize=11,
                 ha="right", va="center", fontweight="bold" if gene == "PAH" else "normal")
    headline(fig, f"{n_num:,} exact numbers: {len(names)} perturbed bodies, reaction by reaction",
             "One band per solved body, one column per bin of the 85,662 reactions, grouped by organ system (colour "
             "strip). Warm: flux rises. Cool: flux falls. Dark: no response.\nThese fields are what the graph neural network is trained "
             "on: a dense, exact target at every reaction of the body.", size=25)
    legend_systems(fig, y=0.02)
    save(fig, "16_exact_fields_reaction_by_reaction", dpi=300)


# ---------------------------------------------------------------- 17 poster of the new set

def poster() -> None:
    from PIL import Image, ImageDraw, ImageFont
    Image.MAX_IMAGE_PIXELS = None
    FIG = SR.FIG
    cols = [["10_one_enzyme_closes_a_whole_body_answers", "16_exact_fields_reaction_by_reaction"],
            ["14_what_the_blood_carries", "13_two_readings_of_the_same_body", "11_less_enzyme_wider_storm"],
            ["12_sixteen_enzymes_sixteen_bodies", "15_the_trained_network_layer_by_layer"]]
    cols = [[t for t in c if (FIG / f"{t}.png").exists()] for c in cols]
    Wd, gap, top = 9000, 60, 620
    cw = (Wd - 4 * gap) // 3
    ims = {t: Image.open(FIG / f"{t}.png").convert("RGB") for c in cols for t in c}
    hs = [sum(int(ims[t].size[1] * cw / ims[t].size[0]) + gap for t in c) for c in cols]
    out = Image.new("RGB", (Wd, top + max(hs) + gap), BG)
    for ci, c in enumerate(cols):
        y = top
        for t in c:
            im = ims[t].resize((cw, int(ims[t].size[1] * cw / ims[t].size[0])), Image.LANCZOS)
            out.paste(im, (gap + ci * (cw + gap), y))
            y += im.size[1] + gap
    dr = ImageDraw.Draw(out)
    f1 = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", 230)
    f2 = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf", 92)
    dr.text((gap * 2, 110), "One closed enzyme, traced through a whole body", fill=INK, font=f1)
    dr.text((gap * 2, 400), "85,662 reactions · 30 organs · 26 exact whole-body quadratic programs · a 12-layer graph neural "
            "network trained on every reaction · every image drawn from the models and runs themselves", fill=INK2, font=f2)
    out.save(FIG / "17_poster_one_closed_enzyme.png")
    pv = out.copy()
    pv.thumbnail((1700, 1700))
    pv.save(FIG / "preview" / "17_poster_one_closed_enzyme.jpg", quality=88)
    log(f"wrote 17_poster_one_closed_enzyme.png ({out.size[0]} x {out.size[1]} px)")


ALL = {"pah_storm": pah_storm, "dose_ladder": dose_ladder, "sixteen": sixteen, "solver_and_network": solver_and_network,
       "blood_traffic": blood_traffic, "wave_trained": wave_trained, "matrix": matrix, "poster": poster}


def main(argv: list[str]) -> None:
    if argv and argv[0] == "compute":
        compute()
        return
    if argv and argv[0] == "book":
        from showcase_fields_book import book_art
        book_art()
        return
    names = argv[1:] if argv and argv[0] == "render" else argv
    for n in names or list(ALL):
        t = time.time()
        ALL[n]()
        log(f"{n}: {time.time() - t:.0f}s")


if __name__ == "__main__":
    main(sys.argv[1:])
