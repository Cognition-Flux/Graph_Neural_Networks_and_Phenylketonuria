"""Figures 3-6 and Extended Data: training, inductive bias, the PKU exam and transfer, and the opened model.

Every panel reads the run's own outputs; a panel whose stage did not run draws a short note instead of data.
"""

from __future__ import annotations

import glob
import json
import sqlite3
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

from ..data import load_atlas, load_graph
from ..interpret.run import SUPERCLASSES, superclass
from . import style as ST
from .fig2 import MET_NAME, SC_COLOR

NAME = {"scratch": "from scratch", "pre": "pre-trained", "premid": "pre- + mid-trained", "mid": "mid-trained",
        "stoichnet": "StoichNet", "transformer": "graph transformer", "gine": "GINE", "gatv2": "GATv2",
        "hypergraph": "hypergraph conv.", "deepsets": "DeepSets (no graph)"}
FAM_COLOR = {"stoichnet": ST.SERIES[0], "transformer": ST.SERIES[1], "gine": ST.SERIES[2], "gatv2": ST.SERIES[3],
             "hypergraph": ST.SERIES[4], "deepsets": ST.SERIES[5]}


def _json(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def _note(ax, text: str) -> None:
    ax.text(0.5, 0.5, text, ha="center", va="center", fontsize=5.5, color=ST.TEXT_SECONDARY, transform=ax.transAxes)
    ax.set_axis_off()


def records(run: Path, stage: str) -> dict[str, dict]:
    out = {}
    for p in sorted(glob.glob(str(run / "gpu" / stage / "*" / "record.json"))):
        r = json.loads(Path(p).read_text())
        out[r["name"]] = r
    return out


def trials(run: Path) -> list[dict]:
    """Every D1 trial: family, state, value, hyper-parameters, and user attributes (n_params, steps)."""
    out = []
    db = run / "gpu" / "d1" / "optuna.db"
    if not db.exists():
        return out
    con = sqlite3.connect(db)
    studies = dict(con.execute("select study_id, study_name from studies").fetchall())
    for tid, sid, state in con.execute("select trial_id, study_id, state from trials").fetchall():
        val = con.execute("select value from trial_values where trial_id=?", (tid,)).fetchone()
        hp = dict(con.execute("select param_name, param_value from trial_params where trial_id=?", (tid,)).fetchall())
        attrs = {k: json.loads(v) for k, v in con.execute("select key, value_json from trial_user_attributes where trial_id=?", (tid,)).fetchall()}
        v = val[0] if val else None
        v = v if v is not None and np.isfinite(v) else None          # a trial with no evaluation in its budget
        out.append({"family": studies[sid].replace("d1_", ""), "state": state, "value": v,
                    "hp": hp, "n_params": attrs.get("params"), "steps": attrs.get("steps")})
    return out


# ---------------------------------------------------------------- Figure 3: training

def panel_architecture(ax, run: Path) -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    ax.set_axis_off()
    g = load_graph(str(run), "redhuman")
    rec = records(run, "regimes")
    params = next(iter(rec.values()))["params"] if rec else 1110001
    boxes = [("node features\nreactions 23 + 6 condition ch.\nmetabolites 23", 0.06, "#eeeeee"),
             ("encoders\n(MLP → 64)", 0.24, "#e3eefb"),
             ("12 × stoichiometric layer\nrxn ← Subᵀ·m, Prodᵀ·m\nmet ← Sub·r, Prod·r\n+ global node + gene node", 0.47, "#cfe1f8"),
             ("head on marker\nexchanges\ny = 1 − softplus(u) ≤ 1", 0.72, "#fde3d3"),
             ("h, d per marker\n(healthy, PKU arm)", 0.91, "#eeeeee")]
    for text, x, col in boxes:
        ax.add_patch(FancyBboxPatch((x - 0.085, 0.22), 0.17, 0.74, boxstyle="round,pad=0.01", color=col, transform=ax.transAxes))
        ax.text(x, 0.59, text, ha="center", va="center", fontsize=4.4, linespacing=1.25, transform=ax.transAxes)
    for (_, x0, _), (_, x1, _) in zip(boxes[:-1], boxes[1:]):
        ax.add_patch(FancyArrowPatch((x0 + 0.087, 0.59), (x1 - 0.087, 0.59), arrowstyle="-|>", mutation_scale=5, lw=0.5,
                                     color=ST.TEXT_SECONDARY, transform=ax.transAxes))
    ax.text(0.5, 0.02, f"tensors (nodes × conditions × width) = ({g.n_mets + g.n_rxns:,} × 16 × 64) per layer · "
                       f"{params:,} parameters", ha="center", fontsize=4.8, color=ST.TEXT_SECONDARY, transform=ax.transAxes)
    ax.set_title("StoichNet: message passing on the signed stoichiometric graph, batched over perturbations", fontweight="normal")


def panel_curriculum(ax, run: Path) -> None:
    pre = _json(run / "gpu" / "pretrain" / "history.json")
    mid = _json(run / "gpu" / "midtrain" / "from_pretrained" / "history.json")
    rec = records(run, "regimes")
    if not pre:
        return _note(ax, "pre-training not run")
    t = [h["seconds"] / 60 for h in pre]
    for kind, col, lab in zip(("redhuman", "humangem", "wholebody"), ST.SERIES[:3], ("single cell", "Human-GEM", "whole body")):
        ax.plot(t, [h["heldout"][kind]["inc_auroc"] for h in pre], color=col, lw=0.8, label=f"pre-training: incidence AUROC, {lab}")
    x0 = t[-1]
    if mid:
        tm = [x0 + h["seconds"] / 60 for h in mid]
        ax.plot(tm, [h["zero_shot_skill"] for h in mid], color=ST.SERIES[4], lw=0.8, label="mid-training: zero-shot atlas skill")
        ax.axvline(x0, color=ST.GRID, lw=0.5)
        x0 = tm[-1]
    names = [n for n in rec if n.startswith("premid")][:3]
    for k, name in enumerate(names):
        h = rec[name]["history"]
        ax.plot([x0 + q["seconds"] / 60 for q in h], [q["residual_skill"] for q in h], color=ST.SERIES[1], lw=0.8,
                alpha=1 - 0.25 * k, label="fine-tuning: validation skill (3 seeds)" if k == 0 else None)
    if names:
        ax.axvline(x0, color=ST.GRID, lw=0.5)
    ax.set_xlabel("wall-clock minutes")
    ax.set_ylabel("held-out score")
    ax.set_ylim(min(-0.05, ax.get_ylim()[0]), 1.02)
    ax.legend(fontsize=4.3, loc="center right", bbox_to_anchor=(1.0, 0.55))
    ax.set_title("curriculum: pre-training → mid-training → fine-tuning", fontweight="normal")


def panel_pretrain_readouts(ax, run: Path) -> None:
    pre = _json(run / "gpu" / "pretrain" / "history.json")
    if not pre:
        return _note(ax, "pre-training not run")
    last = pre[-1]["heldout"]
    metrics = [("comp_acc", "compartment acc."), ("inc_auroc", "incidence AUROC"), ("role_acc", "substrate/product acc."),
               ("rev_auroc", "reversibility AUROC")]
    for k, (kind, lab) in enumerate((("redhuman", "single cell"), ("humangem", "Human-GEM"), ("wholebody", "whole body"))):
        ax.scatter([last[kind][m] for m, _ in metrics], np.arange(len(metrics)) + (k - 1) * 0.18, s=10, color=ST.SERIES[k], label=lab, lw=0)
    ax.set_yticks(range(len(metrics)))
    ax.set_yticklabels([l for _, l in metrics])
    lo = min(last[k][m] for k in ("redhuman", "humangem", "wholebody") for m, _ in metrics)
    ax.set_xlim(max(0.5, np.floor((lo - 0.01) * 50) / 50), 1.0)
    ax.set_xlabel("held-out (masked) score")
    ax.legend(fontsize=4.6, loc="lower left")
    ax.set_title("self-supervised pre-training on three networks", fontweight="normal")


def panel_regimes(ax, run: Path, res: dict | None) -> None:
    rec = records(run, "regimes")
    if not rec:
        return _note(ax, "regimes not run")
    groups: dict[str, list[dict]] = {}
    for name, r in rec.items():
        groups.setdefault(name.rsplit("_s", 1)[0], []).append(r)
    order = [g for g in ("scratch", "pre", "mid", "premid") if g in groups]
    for k, gname in enumerate(order):
        vals = [r["best_val"] for r in groups[gname]]
        ax.scatter(vals, [k] * len(vals), s=10, color=ST.SERIES[k], lw=0, zorder=3)
        ax.plot([min(vals), max(vals)], [k, k], color=ST.SERIES[k], lw=0.8)
        if res:
            tv = [res["metrics"][f"regimes/{gname}_s{s}"]["test_b"]["residual_skill"] for s in range(3)
                  if f"regimes/{gname}_s{s}" in res["metrics"]]
            if tv:
                ax.scatter(tv, [k + 0.28] * len(tv), s=10, marker="D", facecolor="none", edgecolor=ST.SERIES[k], lw=0.6, zorder=3)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([NAME[g] for g in order])
    ax.set_ylim(-0.6, len(order) - 0.2)
    ax.set_xlabel("residual skill (dots: validation; diamonds: Test B)")
    ax.set_title("what pre- and mid-training add", fontweight="normal")


def panel_learning_curves(ax, run: Path) -> None:
    """Validation residual skill against training samples for every regime run (the data-efficiency view)."""
    rec = records(run, "regimes")
    if not rec:
        return _note(ax, "regimes not run")
    col = {"scratch": ST.SERIES[0], "pre": ST.SERIES[1], "premid": ST.SERIES[2], "mid": ST.SERIES[4]}
    seen = set()
    for name, r in sorted(rec.items()):
        g = name.rsplit("_s", 1)[0]
        bd = r["hp_train"].get("batch_defects", 8)
        h = [q for q in r["history"] if np.isfinite(q["residual_skill"])]
        ax.plot([q["step"] * bd for q in h], [q["residual_skill"] for q in h], color=col.get(g, ST.NEUTRAL), lw=0.7,
                alpha=0.9, label=NAME[g] if g not in seen else None)
        seen.add(g)
        for q in r["history"]:
            if q.get("rollback"):
                ax.plot(q["step"] * bd, q["residual_skill"], marker="x", ms=3, color=ST.TEXT, lw=0)
    ax.axhline(0, color=ST.TEXT_SECONDARY, lw=0.4)
    ax.set_xlabel("training samples seen (defect × arm pairs / 2)")
    ax.set_ylabel("validation residual skill")
    ax.legend(fontsize=4.5, loc="lower right")
    ax.set_title("learning curves of every regime run (× : collapse-guard rollback)", fontweight="normal")


def panel_strategies(ax, run: Path, res: dict | None) -> None:
    rec = records(run, "strategies")
    reg = records(run, "regimes")
    if not rec:
        return _note(ax, "fine-tuning strategies not run (fast path)")
    rows = [("full", reg.get("premid_s0"))] + [(k, rec.get(k)) for k in ("last3", "lora", "frozen")]
    rows = [(k, r) for k, r in rows if r]
    trainable = {"full": None}
    y = np.arange(len(rows))
    ax.barh(y, [r["best_val"] for _, r in rows], color=ST.SERIES[0], height=0.55)
    ax.set_yticks(y)
    ax.set_yticklabels([{"full": "full", "last3": "last 3 layers", "lora": "low-rank adapters", "frozen": "frozen + head"}[k] for k, _ in rows])
    ax.set_xlabel("validation residual skill")
    ax.set_title("fine-tuning strategy (pre- + mid-trained backbone)", fontweight="normal")


def fig3(run: Path, out: Path, res: dict | None) -> None:
    J = ST.setup()
    fig = plt.figure(figsize=(ST.mm(J["double"]), ST.mm(140)))
    gs = GridSpec(3, 2, figure=fig, height_ratios=[0.36, 1, 1], hspace=0.62, wspace=0.5)
    pairs = []
    a = fig.add_subplot(gs[0, :]); panel_architecture(a, run); pairs.append((a, "a"))
    a = fig.add_subplot(gs[1, 0]); panel_curriculum(a, run); pairs.append((a, "b"))
    a = fig.add_subplot(gs[1, 1]); panel_pretrain_readouts(a, run); pairs.append((a, "c"))
    a = fig.add_subplot(gs[2, 0]); panel_regimes(a, run, res); pairs.append((a, "d"))
    use_curves = not records(run, "strategies")
    a = fig.add_subplot(gs[2, 1])
    (panel_learning_curves(a, run) if use_curves else panel_strategies(a, run, res)); pairs.append((a, "e"))
    ST.place_letters(fig, pairs)
    ST.save(fig, out, "Fig3", [], "training the graph network (assembled)", assembled=True)
    for name, fn, size in (("Fig3a_architecture", lambda a: panel_architecture(a, run), (183, 45)),
                           ("Fig3b_curriculum", lambda a: panel_curriculum(a, run), (89, 60)),
                           ("Fig3c_pretraining", lambda a: panel_pretrain_readouts(a, run), (89, 55)),
                           ("Fig3d_regimes", lambda a: panel_regimes(a, run, res), (89, 55)),
                           (("Fig3e_learning_curves", lambda a: panel_learning_curves(a, run), (89, 55)) if not records(run, "strategies")
                            else ("Fig3e_strategies", lambda a: panel_strategies(a, run, res), (89, 55)))):
        f, a = plt.subplots(figsize=(ST.mm(size[0]), ST.mm(size[1]))); fn(a); ST.save(f, out / "panels", name)


# ---------------------------------------------------------------- Figure 4: inductive bias, search, controls

def _value_labels(ax, vals, fmt: str = "{:.3f}", suffix: list[str] | None = None) -> None:
    """Value labels just past each bar end (offset in points, so the axis scale cannot throw them away), and x limits
    padded to leave room for them."""
    v = np.asarray(vals, float)
    fin = v[np.isfinite(v)]
    if not len(fin):
        return
    lo, hi = min(0.0, fin.min()), max(0.0, fin.max())
    span = (hi - lo) or 1e-3
    ax.set_xlim(lo - (0.3 * span if lo < 0 else 0.02 * span), hi + 0.3 * span)
    for k, x in enumerate(v):
        if np.isfinite(x):
            ax.annotate(fmt.format(x) + (suffix[k] if suffix else ""), (x, k), xytext=(2 if x >= 0 else -2, 0),
                        textcoords="offset points", va="center", ha="left" if x >= 0 else "right", fontsize=4.5)


def _bar_metric(ax, res: dict, names: list[str], labels: list[str], colors: list[str], metric: str = "residual_skill",
                set_name: str = "test_b") -> None:
    vals = [res["metrics"][n][set_name][metric] if n in res["metrics"] else np.nan for n in names]
    ax.barh(range(len(names)), vals, color=colors, height=0.6)
    _value_labels(ax, vals)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(labels)
    ax.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)


def panel_families(ax, run: Path, res: dict | None) -> None:
    rec = records(run, "families")
    if not rec:                                   # fast path: the plan uses the D1 search results instead
        T = [t for t in trials(run) if t["value"] is not None and np.isfinite(t["value"])]
        if not T:
            return _note(ax, "families not run")
        fams = [f for f in ("deepsets", "gine", "gatv2", "hypergraph", "transformer", "stoichnet") if any(t["family"] == f for t in T)]
        best = [max(t["value"] for t in T if t["family"] == f) for f in fams]
        n = [sum(t["family"] == f for t in T) for f in fams]
        ax.barh(range(len(fams)), best, color=[FAM_COLOR[f] for f in fams], height=0.6)
        _value_labels(ax, best, suffix=[f"  ({m} trials)" for m in n])
        ax.set_yticks(range(len(fams))); ax.set_yticklabels([NAME[f] for f in fams])
        ax.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)
        ax.set_xlabel("validation residual skill, best 3-min search trial (compute-matched)")
        ax.set_title("inductive bias: best search trial per family", fontweight="normal")
        return
    fams = [n for n in ("deepsets", "gine", "gatv2", "hypergraph", "transformer", "stoichnet") if f"{n}_best" in rec]
    if res:
        names = [f"families/{f}_best" for f in fams] + ["baselines/hgb", "baselines/rf", "baselines/ridge", "baselines/subsystem_mean"]
        labels = [NAME[f] for f in fams] + ["gradient boosting", "random forest", "ridge", "subsystem mean"]
        cols = [FAM_COLOR[f] for f in fams] + [ST.NEUTRAL] * 4
        _bar_metric(ax, res, names, labels, cols)
        ax.set_xlabel("Test B residual skill (compute-matched, 5 min each)")
    else:
        vals = [rec[f"{f}_best"]["best_val"] for f in fams]
        ax.barh(range(len(fams)), vals, color=[FAM_COLOR[f] for f in fams], height=0.6)
        ax.set_yticks(range(len(fams))); ax.set_yticklabels([NAME[f] for f in fams])
        ax.set_xlabel("validation residual skill (compute-matched)")
    ax.set_title("inductive bias: graph families vs cheap predictors", fontweight="normal")


def panel_search(ax, run: Path) -> None:
    T = [t for t in trials(run) if t["family"] == "stoichnet" and t["value"] is not None]
    if not T:
        return _note(ax, "search not run")
    keys = ["layers", "width", "dropout", "lr", "weight_decay", "batch_defects", "lambda_E"]
    X = np.array([[float(t["hp"].get(k, np.nan)) for k in keys] for t in T])
    X[:, 3:5] = np.log10(X[:, 3:5])
    lo, hi = np.nanmin(X, 0), np.nanmax(X, 0)
    Z = (X - lo) / np.where(hi > lo, hi - lo, 1)
    v = np.array([t["value"] for t in T])
    for z, val in sorted(zip(Z, v), key=lambda x: x[1]):
        ax.plot(range(len(keys)), z, color=ST.SEQUENTIAL((val - v.min()) / (np.ptp(v) + 1e-9)), lw=0.7)
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels(["layers", "width", "dropout", "log lr", "log wd", "batch", "λ_E"], rotation=30, ha="right")
    ax.set_yticks([0, 1]); ax.set_yticklabels(["min", "max"])
    sm = plt.cm.ScalarMappable(cmap=ST.SEQUENTIAL, norm=plt.Normalize(v.min(), v.max()))
    cb = plt.colorbar(sm, ax=ax, fraction=0.04, pad=0.02); cb.set_label("validation skill", fontsize=5); cb.ax.tick_params(labelsize=4.5)
    ax.set_title(f"search: {len(T)} StoichNet trials (TPE + median pruning)", fontweight="normal")


def panel_scaling(ax, run: Path) -> None:
    T = [t for t in trials(run) if t["value"] is not None and t["n_params"]]
    if not T:
        return _note(ax, "search not run")
    for f in sorted({t["family"] for t in T}):
        sel = [t for t in T if t["family"] == f]
        ax.scatter([t["n_params"] for t in sel], [t["value"] for t in sel], s=9, color=FAM_COLOR.get(f, ST.NEUTRAL), lw=0, label=NAME.get(f, f))
    ax.set_xscale("log")
    ax.set_xlabel("parameters")
    ax.set_ylabel("validation residual skill")
    ax.legend(fontsize=4.4, loc="lower right")
    ax.set_title("capacity vs skill across all search trials", fontweight="normal")


def panel_ablations(ax, run: Path, res: dict | None) -> None:
    rec = records(run, "ablations")
    lab = records(run, "labeling")
    if not (rec or lab) or not res:
        return _note(ax, "feature ablations not run" if not (rec or lab) else "awaiting the locked evaluation")
    names = ["regimes/scratch_s0"] + [f"ablations/{k}" for k in ("subsystem", "thermo", "gpr") if k in rec]
    labels = ["backbone features"] + [{"subsystem": "+ subsystem labels", "thermo": "+ ΔG°′ (thermodynamics)",
                                       "gpr": "+ gene-rule structure"}[n.split("/")[1]] for n in names[1:]]
    cols = [ST.SERIES[0]] + [ST.SERIES[2]] * (len(names) - 1)
    if "distance_s0" in lab:
        names.append("labeling/distance_s0"); labels.append("+ distance to the defect (labeling, exploratory)"); cols.append(ST.SERIES[1])
    _bar_metric(ax, res, names, labels, cols)
    ax.set_xlabel("Test B residual skill (from scratch, seed 0)")
    ax.set_title("which prior knowledge helps", fontweight="normal")


def panel_controls(ax, run: Path, res: dict | None) -> None:
    if not res:
        return _note(ax, "awaiting the locked evaluation")
    names = [f"regimes/scratch_s{s}" for s in range(3)] + ["controls/rewired_s0", "controls/rewired_s1", "controls/shuffled_s0", "controls/style2022_s0"]
    labels = ["real graph, seed 0", "real graph, seed 1", "real graph, seed 2", "rewired graph, seed 0", "rewired graph, seed 1",
              "shuffled labels", "2022-style graph (undirected, unweighted)"]
    _bar_metric(ax, res, names, labels, [ST.SERIES[0]] * 3 + [ST.NEUTRAL] * 3 + [ST.SERIES[3]])
    ax.set_xlabel("Test B residual skill")
    h2 = res.get("H2", {})
    ci = h2.get("residual_skill", {}).get("diff_ci")
    if ci:
        ax.set_title(f"does the wiring matter? (real − best control: 95 % CI [{ci[0]:.3f}, {ci[1]:.3f}])", fontweight="normal")


def fig4(run: Path, out: Path, res: dict | None) -> None:
    J = ST.setup()
    fig = plt.figure(figsize=(ST.mm(J["double"]), ST.mm(165)))
    gs = GridSpec(3, 2, figure=fig, hspace=0.75, wspace=0.75)
    pairs = []
    for k, (fn, pos, lx) in enumerate(((lambda a: panel_families(a, run, res), gs[0, 0], -0.55), (lambda a: panel_search(a, run), gs[0, 1], -0.1),
                                        (lambda a: panel_scaling(a, run), gs[1, 0], -0.2), (lambda a: panel_ablations(a, run, res), gs[1, 1], -0.55),
                                        (lambda a: panel_controls(a, run, res), gs[2, :], -0.3))):
        a = fig.add_subplot(pos); fn(a); pairs.append((a, "abcde"[k]))
    ST.place_letters(fig, pairs)
    ST.save(fig, out, "Fig4", [], "inductive bias, search, knowledge and controls (assembled)", assembled=True)
    for name, fn, size in (("Fig4a_families", lambda a: panel_families(a, run, res), (89, 60)), ("Fig4b_search", lambda a: panel_search(a, run), (89, 55)),
                           ("Fig4c_scaling", lambda a: panel_scaling(a, run), (89, 55)), ("Fig4d_ablations", lambda a: panel_ablations(a, run, res), (89, 45)),
                           ("Fig4e_controls", lambda a: panel_controls(a, run, res), (183, 50))):
        f, a = plt.subplots(figsize=(ST.mm(size[0]), ST.mm(size[1]))); fn(a); ST.save(f, out / "panels", name)


# ---------------------------------------------------------------- Figure 5: the PKU exam, uncertainty, transfer

FOCUS = ["phe_L_e", "phpyr_e", "phlac_e", "pac_e", "2hyoxplac_e", "pheacgln_e", "tyr_L_e", "34hpp_e", "34hpl_e", "hgentis_e",
         "thbpt_e", "dhbpt_e", "CE2705_e"]


def _pred(run: Path, name: str):
    f = run / "gpu" / name / "pred.npz"
    return np.load(f) if f.exists() else None


def panel_exam(ax, run: Path, res: dict | None, which: str, title: str) -> None:
    at = load_atlas(run)
    sp = json.loads((run / "splits.json").read_text())["redhuman"]
    i = int(sp["named"]["PAH"])
    p = _pred(run, which)
    if p is None:
        return _note(ax, "not run")
    col = {m: a for a, m in enumerate(at.marker_mets)}
    mets = [m for m in FOCUS if m in col]
    y = np.arange(len(mets))[::-1]
    s_true = np.array([at.s[i, col[m]] for m in mets])
    s_hat = np.array([p["d"][i, col[m]] - p["h"][i, col[m]] for m in mets])
    ax.barh(y + 0.18, s_true, height=0.34, color=ST.NEUTRAL, label="exact LP")
    ax.barh(y - 0.18, s_hat, height=0.34, color=ST.SERIES[1], label="graph network (PAH never seen)")
    ax.set_yticks(y)
    ax.set_yticklabels([MET_NAME.get(m, m) for m in mets])
    ax.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)
    ax.set_xlabel("shift s = d − h for PAH")
    ax.legend(fontsize=4.5, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    if res and which.startswith("regimes"):
        ex = res["H3"]["exams"].get(which.replace("regimes/", "regimes/"))
        if ex:
            title += f"  (own-signature rank {ex['own_rank']:.0f}; top-5 hits {ex['hits']})"
    ax.set_title(title, fontweight="normal")


def panel_signature_map(ax, run: Path, res: dict | None, best: str | None) -> None:
    if not res or not best:
        return _note(ax, "awaiting the locked evaluation")
    import umap
    at = load_atlas(run)
    p = _pred(run, f"regimes/{best}_s0")
    rows = at.sets["test_b"] + at.sets["test_c"] + at.sets["exam"]
    E = np.nan_to_num(at.E()[rows])
    Eh = np.nan_to_num(at.E(p["d"] - p["h"])[rows])
    Z = umap.UMAP(n_neighbors=12, min_dist=0.3, metric="cosine", random_state=0).fit_transform(np.r_[E, Eh])
    n = len(rows)
    for k in range(n):
        ax.plot(Z[[k, n + k], 0], Z[[k, n + k], 1], color="#d6d6d6", lw=0.3, zorder=1)
    ax.scatter(Z[:n, 0], Z[:n, 1], s=5, color=ST.NEUTRAL, lw=0, label="exact residual", zorder=2)
    ax.scatter(Z[n:, 0], Z[n:, 1], s=5, color=ST.SERIES[0], lw=0, label="predicted residual", zorder=2)
    sp = json.loads((run / "splits.json").read_text())["redhuman"]
    ax.set_axis_off()
    texts, anchors = [], []
    for name in ("PAH", "QDPR", "PCBD1", "GCH1"):
        i = int(sp["named"][name])
        if i in rows:
            k = rows.index(i)
            texts.append(ax.text(*Z[k], name, fontsize=5, color=ST.TEXT)); anchors.append(Z[k])
            texts.append(ax.text(*Z[n + k], name + "*", fontsize=5, color=ST.SERIES[0])); anchors.append(Z[n + k])
    if texts:
        ST.repel(ax, texts, anchors=anchors, leader_min_px=5)
    ax.legend(fontsize=4.5, loc="lower left")
    ax.set_title("held-out defects: exact vs predicted signatures (UMAP, cosine)", fontweight="normal")


def panel_humangem(ax, run: Path, res: dict | None) -> None:
    rec = records(run, "humangem")
    if not rec:
        return _note(ax, "Human-GEM transfer not run")
    if res and res.get("T1", {}).get("settings"):
        st = res["T1"]["settings"]
        ks = sorted({int(k.split("_")[0][1:]) for k in st if k.startswith("k")})
        for init, col in (("transfer", ST.SERIES[0]), ("scratch", ST.NEUTRAL)):
            ax.plot(ks, [st.get(f"k{k}_{init}", {}).get("residual_skill", np.nan) for k in ks], "-o", color=col, lw=0.9, ms=3,
                    label={"transfer": "fine-tuned from the single-cell network", "scratch": "trained from scratch"}[init])
        if "zero_shot" in st:
            ax.axhline(st["zero_shot"]["residual_skill"], color=ST.SERIES[1], lw=0.7, ls="--", label="zero-shot")
        ax.set_ylabel("Human-GEM test residual skill")
    else:
        ks = sorted({int(n.split("_")[0][1:]) for n in rec})
        for init, col in (("transfer", ST.SERIES[0]), ("scratch", ST.NEUTRAL)):
            ax.plot(ks, [rec.get(f"k{k}_{init}", {}).get("best_val", np.nan) for k in ks], "-o", color=col, lw=0.9, ms=3, label=init)
        ax.set_ylabel("validation skill")
    ax.set_xscale("log")
    ax.set_xlabel("Human-GEM defects used for fine-tuning (k)")
    ax.legend(fontsize=4.5)
    ax.set_title("transfer across reconstructions: Recon3-based → Human-GEM", fontweight="normal")


def panel_uncertainty(ax, run: Path, res: dict | None) -> None:
    if not res:
        return _note(ax, "awaiting the locked evaluation")
    c = res["conformal"]
    tri = res["triage"]
    names = ["best"] + [k for k in tri if k.startswith("baselines/")]
    vals = [tri[k]["recall"] for k in names]
    ax.barh(range(len(names)), vals, color=[ST.SERIES[0]] + [ST.NEUTRAL] * (len(names) - 1), height=0.55)
    ax.axvline(tri["best"]["oracle"], color=ST.SERIES[1], lw=0.7, ls="--")
    ax.annotate("oracle ceiling", (tri["best"]["oracle"], -0.45), xytext=(-2, 0), textcoords="offset points", ha="right",
                va="center", fontsize=4.5, color=ST.TEXT_SECONDARY)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(["graph network"] + [n.split("/")[1].replace("_", " ") for n in names[1:]])
    ax.set_xlabel("triage recall at a 50 % LP budget (defect arm)")
    ax.set_title(f"triage; conformal 90 % intervals cover {100 * c['coverage_test_b']['h']:.0f} % (h) and "
                 f"{100 * c['coverage_test_b']['d']:.0f} % (d) of Test B", fontweight="normal")


def panel_verifier(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "posttrain" / "report.json")
    if not rep or "verifier" not in rep:
        return _note(ax, "verifier loop not run")
    for k, (strategy, col) in enumerate((("active", ST.SERIES[0]), ("random", ST.NEUTRAL))):
        cur = rep["verifier"][strategy]
        ax.plot([c["lps"] for c in cur], [c["val"] for c in cur], "-o", color=col, ms=3, lw=0.9,
                label={"active": "active (ensemble disagreement)", "random": "random"}[strategy])
    ax.set_xlabel("exact LP values acquired")
    ax.set_ylabel("validation residual skill")
    ax.legend(fontsize=4.5)
    ax.set_title("post-training with the solver as verifier", fontweight="normal")


def fig5(run: Path, out: Path, res: dict | None) -> None:
    J = ST.setup()
    best = res["best_regime"] if res else None
    fig = plt.figure(figsize=(ST.mm(J["double"]), ST.mm(170)))
    gs = GridSpec(3, 2, figure=fig, hspace=0.7, wspace=0.6)
    fns = [(lambda a: panel_exam(a, run, res, f"regimes/{best or 'premid'}_s0", "strict PKU exam"), gs[0, 0], -0.4),
           (lambda a: panel_signature_map(a, run, res, best), gs[0, 1], -0.05),
           (lambda a: panel_exam(a, run, res, "controls/standard_exam_s0", "standard exam (pathway neighbours seen)"), gs[1, 0], -0.4),
           (lambda a: panel_humangem(a, run, res), gs[1, 1], -0.2),
           (lambda a: panel_uncertainty(a, run, res), gs[2, 0], -0.4),
           (lambda a: panel_verifier(a, run), gs[2, 1], -0.2)]
    pairs = []
    for k, (fn, pos, lx) in enumerate(fns):
        a = fig.add_subplot(pos); fn(a); pairs.append((a, "abcdef"[k]))
    ST.place_letters(fig, pairs)
    ST.save(fig, out, "Fig5", [], "the PKU exam, uncertainty and transfer (assembled)", assembled=True)
    for k, (fn, _, _) in enumerate(fns):
        f, a = plt.subplots(figsize=(ST.mm(89), ST.mm(60))); fn(a)
        ST.save(f, out / "panels", f"Fig5{'abcdef'[k]}_" + ["strict_exam", "signature_map", "standard_exam", "humangem", "triage_conformal", "verifier"][k])


# ---------------------------------------------------------------- Figure 6: opening the model

def panel_attribution_map(axes, run: Path) -> None:
    """Exact LP closure effects vs the model's attribution on the reactions nearest the defect, drawn as the bipartite
    reaction-metabolite graph (currency metabolites hidden), so shared metabolites appear as hubs instead of cliques."""
    import igraph as ig
    from pku_wbm.screen import perturb
    from .fig2 import SYMBOL
    f = run / "gpu" / "interpret" / "attributions.npz"
    if not f.exists():
        for a in axes:
            _note(a, "interpretability not run")
        return
    att = np.load(f)
    g = load_graph(str(run), "redhuman")
    at = load_atlas(run)
    pairs = json.loads((run / "l4_pairs.json").read_text())["pairs"]
    pah = int(json.loads((run / "splits.json").read_text())["redhuman"]["named"]["PAH"])

    def responders(q: int) -> int:                 # exact responders (|Δs| >= 0.02) among the near candidates
        if f"{q}_truth" not in att.files:
            return -1
        ok = (att[f"{q}_kinds"] == "near") & ~att[f"{q}_infeasible"].astype(bool)
        return int((np.abs(att[f"{q}_truth"][ok]) >= 0.02).sum())

    cand_pairs = [q for q, (i, _) in enumerate(pairs) if i == pah] or list(range(len(pairs)))
    q = max(cand_pairs, key=responders)            # the PAH pair with the most exact responders
    i_def, a_mk = pairs[q]
    gene = next((SYMBOL[x] for x in at.defects[i_def]["genes"] if x in SYMBOL), f"defect {i_def}")
    marker = MET_NAME.get(at.marker_mets[a_mk], at.marker_mets[a_mk])
    cands, truth, gx = att[f"{q}_cands"], att[f"{q}_truth"], att[f"{q}_gradxinput_s0"]
    kinds = att[f"{q}_kinds"] if f"{q}_kinds" in att.files else None
    sel = np.flatnonzero(kinds == "near")[:120] if kinds is not None else np.arange(min(120, len(cands)))
    rx = cands[sel]
    S = g.S.tocsc()
    cur = set(perturb.currency_metabolites(g.S).tolist())
    mets = sorted({int(m) for r in rx for m in S.indices[S.indptr[r]:S.indptr[r + 1]] if int(m) not in cur})
    mpos = {m: len(rx) + k for k, m in enumerate(mets)}
    E = [(k, mpos[int(m)]) for k, r in enumerate(rx) for m in S.indices[S.indptr[r]:S.indptr[r + 1]] if int(m) in mpos]
    G = ig.Graph(n=len(rx) + len(mets), edges=E)
    xy = np.asarray(G.layout_kamada_kawai(maxiter=10000).coords)
    vals = {f"exact LP: closure effect on the {gene} → {marker} shift": truth[sel],
            "model: attribution (gradient × input), seed 0": gx[sel]}
    for a, (title, v) in zip(axes, vals.items()):
        for u, w in E:
            a.plot(xy[[u, w], 0], xy[[u, w], 1], color="#e0e0e0", lw=0.3, zorder=1)
        a.scatter(xy[len(rx):, 0], xy[len(rx):, 1], s=2.5, color="#c4c4c4", lw=0, zorder=2)
        vmax = np.nanquantile(np.abs(v), 0.98) + 1e-12
        sc = a.scatter(xy[:len(rx), 0], xy[:len(rx), 1], c=v, cmap=ST.DIVERGING, vmin=-vmax, vmax=vmax, s=9, marker="s",
                       lw=0.2, edgecolor="white", zorder=3)
        a.set_axis_off()
        a.set_title(title, fontweight="normal")
        cb = plt.colorbar(sc, ax=a, fraction=0.035, pad=0.01)
        cb.set_ticks([-vmax, 0, vmax])
        cb.set_ticklabels([f"{-vmax:.2g}", "0", f"{vmax:.2g}"])
        cb.ax.tick_params(labelsize=4.2, width=0.3, length=1.5)
        cb.set_label("effect of closing the reaction", fontsize=4.5)
    n_pos = responders(q)
    axes[0].text(0.0, -0.06, f"{len(rx)} reactions nearest the {gene} defect (squares), their metabolites (dots);\n"
                 f"{n_pos} closures move the exact shift by ≥ 0.02 (currency metabolites hidden)",
                 transform=axes[0].transAxes, fontsize=4.5, color=ST.TEXT_SECONDARY, va="top")


def panel_explainers(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "interpret" / "report.json")
    if not rep:
        return _note(ax, "interpretability not run")
    pairs = rep["explain"]["pairs"]
    methods = [("lp_truth", "LP truth (bracket)"), ("occlusion_s0", "occlusion (model counterfactual)"), ("gradxinput_s0", "gradient × input"),
               ("saliency_s0", "saliency"), ("ig_s0", "integrated gradients"), ("cfmask_s0", "counterfactual mask"),
               ("attention_gatv2", "GATv2 attention"), ("topology_ppr", "personalised PageRank"), ("topology_degree", "degree"),
               ("gradxinput_untrained", "untrained network"), ("random", "random"), ("inverse", "inverse (bracket)")]
    methods = [(m, l) for m, l in methods if any(m in p["methods"] for p in pairs)]
    data = [[p["methods"][m]["auroc"] for p in pairs if m in p["methods"] and np.isfinite(p["methods"][m]["auroc"])] for m, _ in methods]
    bp = ax.boxplot(data, vert=False, widths=0.55, patch_artist=True, showfliers=False, medianprops=dict(color=ST.TEXT, lw=0.6))
    for k, (patch, (m, _)) in enumerate(zip(bp["boxes"], methods)):
        patch.set_facecolor(ST.NEUTRAL if m in ("random", "inverse", "lp_truth", "topology_ppr", "topology_degree", "gradxinput_untrained") else ST.SERIES[0])
        patch.set_linewidth(0.4)
    sg = rep.get("sparsegate", {})
    if sg.get("gate_auroc"):
        ax.boxplot([[x for x in sg["gate_auroc"] if np.isfinite(x)]], positions=[len(methods) + 1], vert=False, widths=0.55,
                   patch_artist=True, showfliers=False, boxprops=dict(facecolor=ST.SERIES[2], lw=0.4), medianprops=dict(color=ST.TEXT, lw=0.6))
    ax.set_yticks(list(range(1, len(methods) + 1)) + ([len(methods) + 1] if sg.get("gate_auroc") else []))
    ax.set_yticklabels([l for _, l in methods] + (["self-explaining gates"] if sg.get("gate_auroc") else []))
    ax.axvline(0.5, color=ST.TEXT_SECONDARY, lw=0.4, ls=":")
    ax.set_xlabel("AUROC against exact closure effects (30 pairs)")
    ax.set_title("which explanations does the solver confirm?", fontweight="normal")


def panel_lens(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "interpret" / "report.json")
    if not rep:
        return _note(ax, "interpretability not run")
    L = rep["logit_lens"]
    x = np.arange(len(L["val_skill"]))
    ax.plot(x, L["val_skill"], "-o", ms=2.5, color=ST.SERIES[0], lw=0.9, label="validation residual skill")
    ax2 = ax.inset_axes([0.62, 0.58, 0.35, 0.34])
    ax2.plot(x, L["pah_family_shift"], "-", color=ST.SERIES[1], lw=0.8)
    ax2.axhline(L["true_pah_family_shift"], color=ST.NEUTRAL, ls="--", lw=0.6)
    ax2.set_title("PAH Phe-family shift read out", fontsize=4.5, fontweight="normal")
    ax2.tick_params(labelsize=4)
    ax.set_xlabel("layer (0 = encoder)")
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_ylabel("tuned-lens skill")
    ax.set_title("where in depth the answer forms (tuned logit lens)", fontweight="normal")


def panel_patching(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "interpret" / "report.json")
    if not rep:
        return _note(ax, "interpretability not run")
    P = rep["patching"]
    G = np.array(P["grid"]).T
    im = ax.imshow(G, aspect="auto", cmap=ST.SEQUENTIAL, vmin=0, vmax=max(1e-6, np.nanmax(G)))
    ax.set_yticks(range(len(P["classes"])))
    ax.set_yticklabels(P["classes"])
    step = max(1, G.shape[1] // 8)
    ax.set_xticks(range(0, G.shape[1], step))
    ax.set_xticklabels([str(k + 1) for k in range(0, G.shape[1], step)])
    ax.set_xlabel("layer patched (healthy-arm activations into the PAH defect run)")
    cb = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("share of the predicted PKU shift removed", fontsize=4.5)
    cb.ax.tick_params(labelsize=4.5)
    ax.set_title("activation patching: where the defect information flows", fontweight="normal")


def panel_probes(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "interpret" / "report.json")
    if not rep:
        return _note(ax, "interpretability not run")
    pr = rep["probes"]
    for name, col in (("best", ST.SERIES[0]), ("twin", ST.SERIES[1]), ("untrained", ST.NEUTRAL)):
        ax.plot(pr[name]["fva_range_r2"], "-", color=col, lw=0.9, label={"best": "trained (best regime)", "twin": "other regime", "untrained": "untrained"}[name] + ": flux range")
        ax.plot(pr[name]["ko_effect_r2"], ":", color=col, lw=0.9)
    ax.set_xlabel("layer (0 = encoder)")
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_ylabel("linear-probe R² (5-fold)")
    ax.legend(fontsize=4.3, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3)
    ax.set_title("does it encode LP quantities?\nsolid: flux range; dotted: knockout growth effect", fontweight="normal")


def panel_embedding(ax, run: Path) -> None:
    f = run / "gpu" / "interpret" / "embedding.npz"
    if not f.exists():
        return _note(ax, "embedding atlas not computed")
    d = np.load(f)
    Z, kind, sc = d["Z"], d["kind"], d["superclass"]
    for k in SUPERCLASSES:
        m = (sc == k) & (kind == 0)
        ax.scatter(Z[m, 0], Z[m, 1], s=0.6, color=SC_COLOR[k], lw=0, rasterized=True, label=k)
    m = kind == 1
    ax.scatter(Z[m, 0], Z[m, 1], s=0.4, color="#c9c9c9", lw=0, rasterized=True, label="metabolites")
    hl = d["highlight"]
    ax.scatter(Z[hl, 0], Z[hl, 1], s=6, facecolor="none", edgecolor="#ec4647", lw=0.5, label="Phe/Tyr/BH4 module")
    ax.set_axis_off()
    ax.legend(fontsize=4.2, markerscale=4, loc="lower left", ncol=2)
    ax.set_title(f"the network as the model sees it:\n{len(Z):,} learned node embeddings (UMAP)", fontweight="normal")


def panel_sae(ax, run: Path) -> None:
    rep = _json(run / "gpu" / "interpret" / "report.json")
    if not rep or "sae" not in rep:
        return _note(ax, "SAE not run")
    feats = rep["sae"]["features"][:14]
    y = np.arange(len(feats))[::-1]
    ax.barh(y, [f["enrichment"] for f in feats], color=[SC_COLOR.get(f["top_superclass"], ST.NEUTRAL) for f in feats], height=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([f"#{f['feature']}: {', '.join(f['top_reactions'][:2])}" for f in feats], fontsize=4.2)
    ax.set_xlabel("enrichment of the feature's top reactions in one class")
    ax.set_title(f"sparse-autoencoder dictionary ({rep['sae']['live']} live of {rep['sae']['n_features']} features; "
                 f"reconstruction R² {rep['sae']['recon_r2']:.2f})", fontweight="normal")


def fig6(run: Path, out: Path) -> None:
    J = ST.setup()
    fig = plt.figure(figsize=(ST.mm(J["double"]), ST.mm(205)))
    gs = GridSpec(4, 2, figure=fig, hspace=0.75, wspace=0.6, height_ratios=[1, 1, 1, 1.2])
    pairs = []
    a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]); panel_attribution_map([a1, a2], run); pairs.append(([a1, a2], "a"))
    a = fig.add_subplot(gs[1, 0]); panel_explainers(a, run); pairs.append((a, "b"))
    a = fig.add_subplot(gs[1, 1]); panel_lens(a, run); pairs.append((a, "c"))
    a = fig.add_subplot(gs[2, 0]); panel_patching(a, run); pairs.append((a, "d"))
    a = fig.add_subplot(gs[2, 1]); panel_probes(a, run); pairs.append((a, "e"))
    a = fig.add_subplot(gs[3, 0]); panel_embedding(a, run); pairs.append((a, "f"))
    a = fig.add_subplot(gs[3, 1]); panel_sae(a, run); pairs.append((a, "g"))
    ST.place_letters(fig, pairs)
    ST.save(fig, out, "Fig6", [], "opening the model (assembled)", assembled=True)
    f, (a1, a2) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(80))); panel_attribution_map([a1, a2], run); ST.save(f, out / "panels", "Fig6a_attribution_map")
    for name, fn, size in (("Fig6b_explainers", panel_explainers, (100, 70)), ("Fig6c_logit_lens", panel_lens, (89, 55)),
                           ("Fig6d_patching", panel_patching, (100, 55)), ("Fig6e_probes", panel_probes, (89, 55)),
                           ("Fig6f_embedding_atlas", panel_embedding, (120, 110)), ("Fig6g_sae", panel_sae, (100, 70))):
        f, a = plt.subplots(figsize=(ST.mm(size[0]), ST.mm(size[1]))); fn(a, run); ST.save(f, out / "panels", name)


# ---------------------------------------------------------------- Extended Data

def ed_qa(run: Path, out: Path) -> None:
    ST.setup()
    qa = _json(run / "qa_redhuman.json")
    if not qa:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(55)), gridspec_kw={"wspace": 0.6})
    checks = [("cold", "cold re-solve (fresh HiGHS)"), ("ipm", "interior point (HighsSession)"), ("glpk", "GLPK (second solver)"),
              ("certificates", "certified values solved")]
    vals = [max(qa[k]["max_rel_err"], 1e-16) for k, _ in checks]
    a.barh(range(len(checks)), vals, color=ST.SERIES[0], height=0.55)
    a.set_xscale("log"); a.axvline(1e-6, color=ST.SERIES[1], lw=0.7, ls="--"); a.text(1e-6, 3.45, " tolerance", fontsize=4.5, color=ST.SERIES[1])
    a.set_yticks(range(len(checks))); a.set_yticklabels([f"{l} (n = {qa[k]['n']})" for k, l in checks])
    a.set_xlabel("largest relative difference to the table")
    a.set_title("gate G2: every independent re-solve agrees", fontweight="normal")
    prov = qa["prov_counts"]
    labels = ["solved", "certified", "cold retry", "infeasible", "unbounded", "failed"]
    b.barh(range(6), prov[1:7], color=[ST.SERIES[0], ST.SERIES[2]] + [ST.NEUTRAL] * 4, height=0.55)
    for k, v in enumerate(prov[1:7]):
        b.text(v, k, f" {v:,}", va="center", fontsize=4.5)
    b.set_yticks(range(6)); b.set_yticklabels(labels); b.set_xlabel("values")
    b.set_title("provenance of the 127,440 atlas values", fontweight="normal")
    ST.save(fig, out, "ED1_solver_qa", [run / "qa_redhuman.json"])


def ed_splits(run: Path, out: Path) -> None:
    ST.setup()
    sp = json.loads((run / "splits.json").read_text())["redhuman"]
    lead = np.asarray(sp["label_leader"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(55)), gridspec_kw={"wspace": 0.5})
    names = ["train", "val", "test_b", "test_c", "exam"]
    raw = [len(sp["sets"][k]) for k in names]
    eff = [sum(1 for i in sp["sets"][k] if lead[i] == i) for k in names]
    y = np.arange(len(names))
    a.barh(y + 0.18, raw, height=0.34, color=ST.NEUTRAL, label="defects")
    a.barh(y - 0.18, eff, height=0.34, color=ST.SERIES[0], label="unique labels (scored)")
    a.set_yticks(y); a.set_yticklabels(["training", "validation", "Test B", "Test C", "strict exam"])
    a.legend(fontsize=4.5); a.set_xlabel("count")
    a.set_title("splits; Test C = whole held-out subsystems:\n" + ", ".join(sp["test_c_subsystems"]), fontweight="normal", fontsize=5)
    nt = sp["nearest_train"]
    for k, (sname, col) in enumerate((("test_b", ST.SERIES[0]), ("test_c", ST.SERIES[1]), ("exam", ST.SERIES[3]))):
        v = [nt[str(i)] for i in sp["sets"][sname] if str(i) in nt and lead[i] == i]
        b.hist(v, bins=20, range=(0, 1), histtype="step", color=col, lw=0.9, label={"test_b": "Test B", "test_c": "Test C", "exam": "exam"}[sname])
    pah = nt[str(sp["named"]["PAH"])]
    b.axvline(pah, color="#ec4647", lw=0.7); b.text(pah, b.get_ylim()[1] * 0.9, " PAH", fontsize=4.5, color="#ec4647")
    b.set_xlabel("highest residual cosine to any training defect"); b.set_ylabel("defects"); b.legend(fontsize=4.5)
    b.set_title("how far each held-out defect is from training", fontweight="normal")
    ST.save(fig, out, "ED3_splits_and_leakage", [run / "splits.json"])


def ed_checks(run: Path, out: Path) -> None:
    ST.setup()
    ck = _json(run / "checks.json")
    if not ck:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(60)), gridspec_kw={"wspace": 0.6, "width_ratios": [0.8, 1.2]})
    sc = ck["scale"]
    vals = [abs(sc["growth_ratio"] / 10 - 1) + 1e-16, sc["max_dev_H"] + 1e-16, sc["max_dev_D"] + 1e-16,
            max(abs(r / 10 - 1) for r in sc["z_ratio"]) + 1e-16]
    a.barh(range(4), vals, color=ST.SERIES[0], height=0.55)
    a.set_xscale("log")
    a.set_yticks(range(4)); a.set_yticklabels(["growth", "healthy arm H", "PKU arm D", "maximal flux z"])
    a.set_xlabel("|value(cap × 10) / (10 × value(cap)) − 1|")
    a.set_title("the cap-free protocol is exactly scale-invariant", fontweight="normal")
    md = ck["medium"]
    names = [MET_NAME.get(m, m) for m in md["markers"]]
    y = np.arange(len(names))[::-1]
    for off, key, col, lab in ((0.18, "capfree", ST.SERIES[0], "cap-free medium (z_PAH 45.5, Phe-limited)"),
                               (-0.18, "probe", ST.SERIES[1], "first probe's medium (z_PAH 9.9, O₂-limited)")):
        h, d = np.array(md[key]["h"]), np.array(md[key]["d"])
        for yy, hh, dd in zip(y + off, h, d):
            b.plot([hh, dd], [yy, yy], color=col, lw=0.8, alpha=0.6)
        b.scatter(h, y + off, s=7, color=col, marker="o", lw=0, label=lab + ": healthy")
        b.scatter(d, y + off, s=9, color=col, marker="D", facecolor="none", lw=0.6, label=lab + ": PKU")
    b.set_yticks(y); b.set_yticklabels(names)
    b.set_xlabel("maximal secretion / wild type (PAH defect)")
    b.legend(fontsize=4.2, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=1)
    ST.save(fig, out, "ED2_scale_invariance_and_medium", [run / "checks.json"])


def ed_trials(run: Path, out: Path) -> None:
    ST.setup()
    T = [t for t in trials(run) if t["value"] is not None]
    if not T:
        return
    fig, a = plt.subplots(figsize=(ST.mm(120), ST.mm(55)))
    fams = [f for f in ("deepsets", "gine", "gatv2", "hypergraph", "transformer", "stoichnet") if any(t["family"] == f for t in T)]
    for k, f in enumerate(fams):
        v = [t["value"] for t in T if t["family"] == f]
        a.scatter(v, np.full(len(v), k) + np.random.default_rng(k).uniform(-0.15, 0.15, len(v)), s=9, color=FAM_COLOR[f], lw=0)
    pr = [t for t in trials(run) if t["value"] is None]
    a.set_yticks(range(len(fams))); a.set_yticklabels([NAME[f] for f in fams])
    a.set_xlabel("validation residual skill (3-minute budget per trial)")
    a.set_title(f"all completed search trials ({len(T)}; {len(pr)} pruned or failed)", fontweight="normal")
    ST.save(fig, out, "ED5_search_trials", [run / "gpu" / "d1" / "optuna.db"])


def ed_pretrain(run: Path, out: Path) -> None:
    ST.setup()
    pre = _json(run / "gpu" / "pretrain" / "history.json")
    if not pre:
        return
    fig, axes = plt.subplots(1, 4, figsize=(ST.mm(183), ST.mm(45)), gridspec_kw={"wspace": 0.45})
    t = [h["seconds"] / 60 for h in pre]
    for a, (m, lab) in zip(axes, (("comp_acc", "compartment accuracy"), ("inc_auroc", "incidence AUROC"),
                                   ("role_acc", "substrate/product accuracy"), ("rev_auroc", "reversibility AUROC"))):
        for k, (kind, nm) in enumerate((("redhuman", "single cell"), ("humangem", "Human-GEM"), ("wholebody", "whole body"))):
            a.plot(t, [h["heldout"][kind][m] for h in pre], color=ST.SERIES[k], lw=0.8, label=nm)
        a.set_title(lab, fontweight="normal"); a.set_xlabel("minutes")
    axes[0].legend(fontsize=4.5)
    ST.save(fig, out, "ED8_pretraining_objectives", [run / "gpu" / "pretrain" / "history.json"])


def ed_humangem(run: Path, out: Path) -> None:
    ST.setup()
    if not (run / "atlas_humangem.npz").exists():
        return
    from scipy.cluster.hierarchy import leaves_list, linkage
    at = load_atlas(run, "humangem")
    done = np.isfinite(at.h).all(1)
    s = at.s[done]
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(70)), gridspec_kw={"wspace": 0.95, "width_ratios": [1.3, 1]})
    r = leaves_list(linkage(np.nan_to_num(s), "average"))
    c = leaves_list(linkage(np.nan_to_num(s).T, "average"))
    im = a.imshow(s[r][:, c], aspect="auto", cmap=ST.DIVERGING, vmin=-1, vmax=1, rasterized=True)
    a.set_xlabel(f"{s.shape[1]} markers"); a.set_ylabel(f"{s.shape[0]} Human-GEM defects")
    a.set_xticks([]); a.set_yticks([])
    cb = plt.colorbar(im, ax=a, fraction=0.04, pad=0.02); cb.set_label("shift s", fontsize=5); cb.ax.tick_params(labelsize=4.5)
    a.set_title("exact Human-GEM v2.1.1 atlas (cap-free protocol)", fontweight="normal")
    sp = json.loads((run / "splits.json").read_text())["humangem"]
    i = sp["named"].get("PAH")
    if i is not None:
        o = np.argsort(-np.abs(np.nan_to_num(at.s[i])))[:12]
        b.barh(range(len(o))[::-1], at.s[i, o], color=[ST.SERIES[1] if v > 0 else ST.SERIES[0] for v in at.s[i, o]], height=0.6)
        names = load_graph(str(run), "humangem").extra["met_names"]
        g = load_graph(str(run), "humangem")
        b.set_yticks(range(len(o))[::-1]); b.set_yticklabels([names[g.mets.index(m)] if m in g.mets else m for m in np.array(at.marker_mets)[o]])
        b.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)
        b.set_xlabel("shift s for PAH (MAR08539)")
        b.set_title("the PKU signature in Human-GEM", fontweight="normal")
    ST.save(fig, out, "ED9_humangem_atlas", [run / "atlas_humangem.npz"])


def ed_baselines(run: Path, out: Path, res: dict | None = None) -> None:
    """ED6: the cheap predictors. Validation residual skill of the grid-selected trees refit on train + validation (as
    used in H1; partly in-sample on validation) and fit on train only (as the networks are), and Test B once unlocked."""
    ST.setup()
    info = _json(run / "gpu" / "baselines" / "info.json")
    tro = _json(run / "gpu" / "baselines_trainonly" / "info.json")
    if not info:
        return
    at = load_atlas(run)
    from ..train.common import val_metrics
    va = at.sets["val"]
    rows = []
    for name in ("train_mean", "subsystem_mean", "ridge", "rf", "hgb", "lp_informed_tree"):
        f = run / "gpu" / "baselines" / f"{name}.npz"
        if f.exists():
            p = np.load(f)
            v = val_metrics(at.h[va], at.d[va], p["h"][va], p["d"][va], at.c)["residual_skill"]
            t = res["metrics"].get(f"baselines/{name}", {}).get("test_b", {}).get("residual_skill") if res else None
            rows.append((name, v, t, "refit on train + validation"))
    for name in ("ridge", "rf", "hgb"):
        if tro and name in tro:
            t = res["metrics"].get(f"baselines_trainonly/{name}", {}).get("test_b", {}).get("residual_skill") if res else None
            rows.append((name, tro[name]["val"]["residual_skill"], t, "train only"))
    label = {"train_mean": "training mean", "subsystem_mean": "subsystem mean", "ridge": "ridge", "rf": "random forest",
             "hgb": "gradient boosting", "lp_informed_tree": "LP-informed tree (wild-type flux; informative)"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(62)), gridspec_kw={"wspace": 0.9})
    y = np.arange(len(rows))
    cols = [ST.SERIES[0] if r[3] == "train only" else ST.NEUTRAL for r in rows]
    a.barh(y, [r[1] for r in rows], color=cols, height=0.6)
    a.set_yticks(y); a.set_yticklabels([f"{label[r[0]]} ({r[3]})" for r in rows], fontsize=4.6)
    a.invert_yaxis()
    _value_labels(a, [r[1] for r in rows])
    a.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)
    a.set_xlabel("validation residual skill")
    a.set_title("cheap predictors on validation (grey: refit on train + val, in-sample)", fontweight="normal")
    if res:
        tv = [r[2] if r[2] is not None else np.nan for r in rows]
        b.barh(y, tv, color=cols, height=0.6)
        b.set_yticks(y); b.set_yticklabels([label[r[0]] for r in rows], fontsize=4.6)
        b.invert_yaxis()
        _value_labels(b, tv)
        b.axvline(0, color=ST.TEXT_SECONDARY, lw=0.4)
        b.set_xlabel("Test B residual skill")
        b.set_title("the same predictors on Test B", fontweight="normal")
    else:
        _note(b, "awaiting the locked evaluation")
    ST.save(fig, out, "ED6_baselines", [run / "gpu" / "baselines" / "info.json"])


def ed_posttrain(run: Path, out: Path) -> None:
    ST.setup()
    rep = _json(run / "gpu" / "posttrain" / "report.json")
    if not rep:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(60)), gridspec_kw={"wspace": 0.8})
    a.bar([0, 1], [rep["violation_before"], rep["violation_after"]], color=[ST.NEUTRAL, ST.SERIES[0]], width=0.55)
    a.set_xticks([0, 1]); a.set_xticklabels(["before", "after consistency\npost-training"])
    a.set_ylabel("share of predictions that rise\nwhen one more reaction closes")
    a.set_title("LP monotonicity (label-free post-training)", fontweight="normal")
    di = rep.get("distillation", {})
    top = di.get("top", [])[:12]
    if top:
        b.barh(range(len(top))[::-1], [c for _, c in top], color=[ST.SERIES[1] if c > 0 else ST.SERIES[0] for _, c in top], height=0.6)
        b.set_yticks(range(len(top))[::-1]); b.set_yticklabels([n for n, _ in top], fontsize=4.5)
        b.set_xlabel("standardised coefficient")
        fid = di.get("fidelity_r2", {})
        b.set_title(f"sparse surrogate of the network (fidelity R²: val {fid.get('val', np.nan):.2f}, Test B {fid.get('test_b', np.nan):.2f})", fontweight="normal")
    ST.save(fig, out, "ED7_posttraining", [run / "gpu" / "posttrain" / "report.json"])


def ed_compute(run: Path, out: Path) -> None:
    ST.setup()
    man = _json(run / "manifest.json")
    rows = []
    for k, v in (man or {}).get("stages", {}).items():
        rows.append((k, v.get("n_solves", ""), f"{v.get('lp_cpu_min', v.get('seconds', 0) / 60 if isinstance(v.get('seconds'), (int, float)) else 0):.1f}" if isinstance(v.get("lp_cpu_min", v.get("seconds")), (int, float)) else ""))
    recs = [json.loads(Path(p).read_text()) for p in glob.glob(str(run / "gpu" / "*" / "*" / "record.json"))]
    by = {}
    for r in recs:
        by.setdefault(r["stage"], []).append(r["seconds"] / 60)
    fig, (a, b) = plt.subplots(1, 2, figsize=(ST.mm(183), ST.mm(70)), gridspec_kw={"wspace": 0.6})
    st = sorted(by, key=lambda k: -sum(by[k]))
    a.barh(range(len(st)), [sum(by[k]) for k in st], color=ST.SERIES[0], height=0.55)
    a.set_yticks(range(len(st))); a.set_yticklabels([f"{k} ({len(by[k])} runs)" for k in st])
    a.set_xlabel("GPU minutes (fine-tuning runs)")
    a.set_title("GPU compute by stage", fontweight="normal")
    from .fig1 import lp_counts
    names = {"atlas_redhuman": "defect atlas (single cell)", "l2": "mid-training perturbations", "atlas_humangem": "Human-GEM atlas",
             "l4": "explanation truth", "l6": "probe targets (FVA, knockouts)", "verifier": "verifier-in-the-loop"}
    lp = [(names.get(k, k), v) for k, v in lp_counts(run).items() if v]
    b.barh(range(len(lp)), [v for _, v in lp], color=ST.SERIES[2], height=0.55)
    b.set_yticks(range(len(lp))); b.set_yticklabels([k for k, _ in lp])
    b.set_xlabel("linear programs solved")
    b.set_title(f"exact LP labels: {sum(v for _, v in lp):,} LPs", fontweight="normal")
    ST.save(fig, out, "ED10_compute", [run / "manifest.json"])


def ed_markers(run: Path, out: Path, res: dict | None) -> None:
    if not res:
        return
    ST.setup()
    from .. import metrics as M
    at = load_atlas(run)
    best = res["best_regime"]
    tb = at.sets["test_b"]
    E = at.E()
    names = [f"regimes/{best}_s0", "baselines/hgb", "baselines/rf"]
    sk = {}
    for n in names:
        f = run / "gpu" / (n + "/pred.npz") if not n.startswith("baselines") else run / "gpu" / (n + ".npz")
        if not f.exists():
            continue
        p = np.load(f)
        Eh = at.E(p["d"] - p["h"])
        sk[n] = [M.residual_skill(E[tb][:, [k]], Eh[tb][:, [k]]) for k in range(E.shape[1])]
    if not sk:
        return
    o = np.argsort(-np.nan_to_num(np.array(sk[names[0]])))
    fig, a = plt.subplots(figsize=(ST.mm(183), ST.mm(55)))
    for k, (n, v) in enumerate(sk.items()):
        a.plot(np.arange(len(o)), np.clip(np.array(v)[o], -1, 1), "o", ms=1.8, color=[ST.SERIES[0], ST.NEUTRAL, ST.SERIES[3]][k],
               label={0: "graph network (best regime, seed 0)", 1: "gradient boosting", 2: "random forest"}[k])
    a.axhline(0, color=ST.TEXT_SECONDARY, lw=0.4)
    a.set_xlabel("markers (sorted by the network's skill)"); a.set_ylabel("Test B residual skill per marker")
    a.legend(fontsize=4.5)
    ST.save(fig, out, "ED4_per_marker", [])


def make_all(run: Path, out: Path) -> None:
    res = _json(run / "gpu" / "evaluate" / "results.json")
    fig3(run, out, res)
    fig4(run, out, res)
    fig5(run, out, res)
    fig6(run, out)
    ed = out / "extended_data"
    for fn in (ed_qa, ed_splits, ed_checks, ed_trials, ed_pretrain, ed_humangem, ed_posttrain, ed_compute):
        try:
            fn(run, ed)
        except Exception as e:                      # one broken panel must not stop the others
            print(f"extended data {fn.__name__}: {type(e).__name__}: {e}")
    for fn in (ed_markers, ed_baselines):
        try:
            fn(run, ed, res)
        except Exception as e:
            print(f"extended data {fn.__name__}: {type(e).__name__}: {e}")
