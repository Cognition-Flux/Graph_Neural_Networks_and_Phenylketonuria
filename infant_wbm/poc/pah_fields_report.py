"""Read-outs of pah_fields.py: exact tables from the deviation fields, the network's scores, one figure, NOTE.md."""

from __future__ import annotations

import json
import pickle
import re

import numpy as np

from pah_fields import DOSES, OUT, RESP, log, tf
from pah_fields_train import blood_exchanges, hop_distance, load_fields, reference

LABEL = {"": "Blood, diet, excretion"}


def cos(a: np.ndarray, b: np.ndarray) -> float:
    return float(a @ b / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-30))


def report() -> None:
    v_ref, rxns, organs = reference()
    fields = {f["name"]: f for d in ("open", "std") for f in load_fields(d)}
    solved = [json.loads(x) for x in (OUT / "solve.jsonl").read_text().splitlines()]
    with open(OUT / "cb_model.pkl", "rb") as fh:
        cb = pickle.load(fh)
    S = cb.S.tocsc()
    n = len(rxns)
    R: dict = dict(n_reactions=n, solver=[{k: s.get(k) for k in ("name", "status", "raw", "seconds", "l2", "n_resp")}
                                          for s in sorted(solved, key=lambda s: s["name"])])
    pah0 = fields["PAH_r0_open"]
    d0 = pah0["delta"]
    free = np.ones(n, bool)
    free[pah0["R"]] = False

    # 1. dose
    R["dose"] = []
    for r in sorted(DOSES, reverse=True):
        f = fields.get(f"PAH_r{r:g}_open")
        if f:
            d = f["delta"]
            R["dose"].append(dict(r=r, l2=float(np.linalg.norm(d)), n_resp=int((np.abs(d) >= RESP).sum()),
                                  cos_with_r0=cos(d, d0), l2_if_linear=float((1 - r) * np.linalg.norm(d0)),
                                  resid_vs_scaled=float(np.linalg.norm(d - (1 - r) * d0) / np.linalg.norm(d))))
    # 2. organs
    names = sorted(set(organs))
    cols = [k for k in fields if k.endswith("_open") and (k.startswith("PAH_r0_") or not k.startswith("PAH"))]
    cols = ["PAH_r0_open"] + sorted(c for c in cols if c != "PAH_r0_open")
    share = np.array([[float((fields[c]["delta"][organs == o] ** 2).sum()) for c in cols] for o in names])
    share = share / share.sum(0, keepdims=True)
    order = np.argsort(-share[:, 0])
    R["organs"] = [dict(organ=LABEL.get(names[i], names[i]), n_rxn=int((organs == names[i]).sum()),
                        l2=float(np.linalg.norm(d0[organs == names[i]])),
                        n_resp=int((np.abs(d0[organs == names[i]]) >= RESP).sum()),
                        share={c: float(share[i, j]) for j, c in enumerate(cols)}) for i in order]
    # 3. distance
    dist = hop_distance(S, pah0["R"])
    R["hops"] = []
    tot = float((d0[free] ** 2).sum())
    for h in range(1, int(min(dist[free].max(), 14)) + 1):
        m = free & (dist == h)
        if m.any():
            R["hops"].append(dict(hop=h, n=int(m.sum()), resp_frac=float((np.abs(d0[m]) >= RESP).mean()),
                                  median_abs=float(np.median(np.abs(d0[m]))),
                                  cum_share=float((d0[free & (dist <= h)] ** 2).sum() / tot)))
    R["hops_unreached"] = int((free & (dist > 30)).sum())
    # 4. top reactions
    top = np.argsort(-np.abs(np.where(free, d0, 0)))[:40]
    R["top_reactions"] = [dict(rxn=rxns[i], delta=float(d0[i]), ref=float(v_ref[i]), hop=int(dist[i])) for i in top]
    R["pah_copies"] = [dict(rxn=rxns[i], ref=float(v_ref[i])) for i in pah0["R"] if abs(v_ref[i]) > 1e-6]
    # 5. carriers between organs and blood
    ex = blood_exchanges(rxns, organs)
    car = sorted(((m, float(np.abs(d0[idx]).sum()), float(d0[idx].sum())) for m, idx in ex.items()),
                 key=lambda t: -t[1])
    R["carriers"] = [dict(met=m, abs_sum=a, net=s) for m, a, s in car[:30]]
    R["carrier_detail"] = {}
    for m in ("tyr_L", "phe_L", "dopa", "phpyr"):
        if m in ex:
            idx = np.array(ex[m])
            o = np.argsort(-np.abs(d0[idx]))[:6]
            R["carrier_detail"][m] = [dict(rxn=rxns[idx[i]], delta=float(d0[idx[i]]), ref=float(v_ref[idx[i]]))
                                      for i in o]
    # 6. body boundary: diet, urine, faeces, air, sweat
    edge = [i for i, r in enumerate(rxns) if re.match(r"^(Diet_EX_|EX_.*\[(u|fe|a|sw)\]|Excretion_EX_)", r)]
    edge = sorted(edge, key=lambda i: -abs(d0[i]))[:20]
    R["boundary"] = [dict(rxn=rxns[i], delta=float(d0[i]), ref=float(v_ref[i])) for i in edge]
    # 7. similarity of fields
    keys = [k for k in fields if k.endswith("_open")]
    R["similarity"] = dict(names=keys, cos=[[cos(fields[a]["delta"], fields[b]["delta"]) for b in keys] for a in keys])
    R["similarity_tf"] = [[cos(tf(fields[a]["delta"]), tf(fields[b]["delta"])) for b in keys] for a in keys]
    # 8. the network
    if (OUT / "scores.json").exists():
        R["scores"] = json.loads((OUT / "scores.json").read_text())
        R["history"] = json.loads((OUT / "train_history.json").read_text())
        P = np.load(OUT / "pred.npz", allow_pickle=True)
        k = list(P["names"]).index("PAH_r0_open")
        p, y, test = P["pred"][:, k], tf(d0), P["test_org"] & free
        big = test & (np.abs(d0) >= 0.01)
        hit = big & (np.sign(p) == np.sign(y)) & (np.abs(p) >= 0.5 * np.abs(y))
        R["held_big"] = dict(n=int(big.sum()), network_right=int(hit.sum()))
        miss = np.flatnonzero(big & ~hit)
        miss = miss[np.argsort(-np.abs(d0[miss]))][:25]
        R["surprises"] = [dict(rxn=rxns[i], delta=float(d0[i]), pred_tf=float(p[i]), true_tf=float(y[i]),
                               hop=int(dist[i])) for i in miss]
    if (OUT / "interpret.npz").exists():
        from scipy.stats import spearmanr
        z = np.load(OUT / "interpret.npz", allow_pickle=True)
        R["carriers_network"] = dict(
            rho=float(spearmanr(z["exact"], z["effect"]).statistic),
            top=[dict(met=str(m), effect=float(e), exact=float(x)) for m, e, x in
                 sorted(zip(z["probe"], z["effect"], z["exact"]), key=lambda t: -t[1])[:15]])
        org = [str(o) for o in z["organs"]]
        exact_l2 = np.array([np.linalg.norm(d0[organs == o]) / np.sqrt((organs == o).sum()) for o in org])
        R["wave"] = dict(organs=org, last_layer=[float(x) for x in z["wave"][-1]],
                         rho_last_layer_vs_exact=float(spearmanr(z["wave"][-1], exact_l2).statistic),
                         first_layer_reached={o: int(np.argmax(z["wave"][:, j] > 0.1 * z["wave"][-1, j]))
                                              for j, o in enumerate(org)})
    if (OUT / "scores_unseen.json").exists():
        R["unseen"] = json.loads((OUT / "scores_unseen.json").read_text())
    if (OUT / "scores_rand.json").exists():
        R["scores_rand"] = json.loads((OUT / "scores_rand.json").read_text())
        R["history_rand"] = json.loads((OUT / "train_history_rand.json").read_text())
    (OUT / "report.json").write_text(json.dumps(R, indent=1, default=float))
    figure(R, cols, names, share, order)
    note(R, cols)
    log(f"wrote {OUT / 'report.json'}")


def figure(R: dict, cols: list[str], names: list[str], share: np.ndarray, order: np.ndarray) -> None:
    import matplotlib.pyplot as plt
    from pku_poc.figures import style as ST
    from pku_wbm.report.style import NEUTRAL, SERIES, TEXT_SECONDARY
    ST.setup("nature")
    fig = plt.figure(figsize=(ST.mm(183), ST.mm(128)))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.35, 1, 1, 1], hspace=0.5, wspace=0.75,
                          left=0.125, right=0.985, top=0.92, bottom=0.115)

    # a. where the deviation lands (exact)
    ax = fig.add_subplot(gs[:, 0])
    keep = order[:18]
    M = share[keep] * 100
    im = ax.imshow(M, aspect="auto", cmap=ST.SEQUENTIAL, vmin=0, vmax=max(40.0, float(M.max())))
    ax.set_yticks(range(len(keep)), [LABEL.get(names[i], names[i]) for i in keep])
    ax.set_xticks(range(len(cols)), [c.split("_")[0] for c in cols], rotation=50, ha="right")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if M[i, j] >= 5:
                ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=4.5,
                        color="white" if M[i, j] > 0.55 * im.get_clim()[1] else "#222222")
    ax.set_title("a  Where the deviation lands\n    % of squared flux change", pad=4)
    ax.set_xlabel("closed enzyme")
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)

    # b. dose
    ax = fig.add_subplot(gs[0, 1])
    d = R["dose"]
    ax.plot([0, 1], [0, d[-1]["l2"]], color=NEUTRAL, lw=0.7, ls=(0, (3, 2)))
    ax.plot([1 - q["r"] for q in d], [q["l2"] for q in d], color=SERIES[0], marker="o", ms=3.2)
    ax.text(0.30, 0.58 * d[-1]["l2"], "straight\nline", color=TEXT_SECONDARY, fontsize=5, ha="right")
    ax.set_xlabel("PAH activity lost")
    ax.set_ylabel("size of the deviation, ‖Δ‖")
    ax.set_xlim(0, 1.04)
    ax.set_ylim(0, None)
    ax.set_title("b  Dose", pad=4)

    # c. distance
    ax = fig.add_subplot(gs[0, 2])
    h = R["hops"]
    ax.bar([q["hop"] for q in h], [100 * q["resp_frac"] for q in h], color=SERIES[0], width=0.7)
    ax.set_xlabel("hops from PAH")
    ax.set_ylabel("reactions that respond, %")
    ax.set_title("c  Distance", pad=4)

    # d. carriers
    ax = fig.add_subplot(gs[0, 3])
    c = R["carriers"][:10][::-1]
    ax.barh(range(len(c)), [q["abs_sum"] for q in c], color=SERIES[0], height=0.66)
    ax.set_yticks(range(len(c)), [q["met"] for q in c])
    ax.set_xlabel("organ–blood exchange\nchange, Σ|Δ|")
    ax.set_title("d  Blood carriers", pad=4)

    # e. which defects look like PAH
    ax = fig.add_subplot(gs[1, 1])
    S = R["similarity"]
    nm = [x.replace("_open", "") for x in S["names"]]
    k = nm.index("PAH_r0")
    oth = [(nm[j].split("_")[0], S["cos"][k][j]) for j in range(len(nm)) if not nm[j].startswith("PAH")]
    oth = sorted(oth, key=lambda t: t[1])
    ax.barh(range(len(oth)), [v for _, v in oth], color=SERIES[0], height=0.66)
    ax.set_yticks(range(len(oth)), [a for a, _ in oth])
    ax.set_xlim(0, 1)
    ax.set_xlabel("cosine with the PAH field")
    ax.set_title("e  Defects like PAH", pad=4)

    # f. three tests of the network against the best plain guess
    ax = fig.add_subplot(gs[1, 2])
    rows = []
    if "scores" in R:
        q = R["scores"]["fields"]["PAH_r0_open"]
        rows.append(("new organs", q["network"]["auroc"], q["copy"]["auroc"]))
    if "scores_rand" in R:
        q = R["scores_rand"]["fields"]["PAH_r0_open"]
        rows.append(("hidden\nreactions", q["network"]["auroc"], q["copy"]["auroc"]))
    if "unseen" in R:
        u = list(R["unseen"].values())
        rows.append((f"new genes\n(median of {len(u)})", float(np.median([x["network"]["auroc"] for x in u])),
                     float(np.median([x["mean_abs_field"]["auroc"] for x in u]))))
    if rows:
        y = np.arange(len(rows))[::-1]
        ax.barh(y + 0.19, [r_[1] for r_ in rows], height=0.34, color=SERIES[0], label="network")
        ax.barh(y - 0.19, [r_[2] for r_ in rows], height=0.34, color=SERIES[1], label="plain guess")
        for yy, r_ in zip(y, rows):
            ax.text(r_[1] + 0.01, yy + 0.19, f"{r_[1]:.2f}", va="center", fontsize=5, color=TEXT_SECONDARY)
            ax.text(r_[2] + 0.01, yy - 0.19, f"{r_[2]:.2f}", va="center", fontsize=5, color=TEXT_SECONDARY)
        ax.axvline(0.5, color=NEUTRAL, lw=0.6, ls=(0, (3, 2)))
        ax.set_yticks(y, [r_[0] for r_ in rows])
        ax.set_xlim(0.4, 1.05)
        ax.set_xlabel("AUROC for responders")
        ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.3), ncol=2, fontsize=5, handlelength=1.0,
                  columnspacing=0.8)
    ax.set_title("f  Network vs plain guess", pad=4)

    # g. learning curve
    ax = fig.add_subplot(gs[1, 3])
    if "history" in R:
        hh = R["history"]
        st = [q["step"] for q in hh]
        ax.plot(st, [q["train_skill"] for q in hh], color=SERIES[0])
        ax.plot(st, [q["held_skill"] for q in hh], color=SERIES[1])
        ax.axhline(0, color=NEUTRAL, lw=0.6, ls=(0, (3, 2)))
        ax.text(st[-1], hh[-1]["train_skill"], " trained\n organs", color=TEXT_SECONDARY, fontsize=5, va="center")
        ax.text(st[-1], hh[-1]["held_skill"], " held-out\n organs", color=TEXT_SECONDARY, fontsize=5, va="center")
        if "history_rand" in R:
            h2 = R["history_rand"]
            ax.plot([q["step"] for q in h2], [q["held_skill"] for q in h2], color=SERIES[2])
            ax.text(h2[-1]["step"], h2[-1]["held_skill"], " hidden\n reactions", color=TEXT_SECONDARY, fontsize=5,
                    va="center")
        ax.set_xlim(0, st[-1] * 1.5)
        ax.set_xlabel("training step")
        ax.set_ylabel("skill on the PAH field")
    ax.set_title("g  Learning curves", pad=4)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_pah_fields.{ext}", dpi=300)
    plt.close(fig)


def note(R: dict, cols: list[str]) -> None:
    L: list[str] = []
    A = L.append
    A("# PAH deviation fields on the infant whole-body model: first numbers\n")
    A(f"Run folder: `{OUT}`. Female day-1 infant whole-body model, {R['n_reactions']:,} reactions. A one-hour run, "
      "not a study: one model, one healthy reference state, one training seed.\n")
    A("## The exact object\n")
    A("The healthy reference is the authors' min-norm flux (unique). A defect scales the flux of a gene's reactions "
      "to r times the reference and the body reroutes as little as it can (least squares, inside the model's "
      "bounds, growth fixed). The deviation field Δ is unique. A reaction responds when |Δ| ≥ 0.001.\n")
    ok = [x for x in R["solver"] if x["status"] == "optimal"]
    bad = [x for x in R["solver"] if x["status"] != "optimal"]
    A(f"- Solved: **{len(ok)}** of {len(R['solver'])} QPs, median {np.median([x['seconds'] for x in ok]):.0f} s each "
      "(Clarabel, 6 processes).")
    A("- Not solved: " + ", ".join(f"{x['name']} ({x['raw']})" for x in bad) + ".\n")
    A("## Dose: how the PAH field grows\n")
    A("| PAH activity r | ‖Δ‖ | if it scaled linearly | responding reactions | cosine with r = 0 |")
    A("|---|---|---|---|---|")
    for d in R["dose"]:
        A(f"| {d['r']:g} | {d['l2']:.3f} | {d['l2_if_linear']:.3f} | {d['n_resp']:,} | {d['cos_with_r0']:.3f} |")
    A("\n## Where the deviation lands (share of squared flux change, %)\n")
    A("| Organ | " + " | ".join(c.split("_")[0] for c in cols) + " |")
    A("|---|" + "---|" * len(cols))
    for o in R["organs"][:14]:
        A(f"| {o['organ']} | " + " | ".join(f"{100 * o['share'][c]:.1f}" for c in cols) + " |")
    A("\n## Distance from PAH (PAH closed)\n")
    A("| Hops | Reactions | Responding | Cumulative share of the squared change |")
    A("|---|---|---|---|")
    for h in R["hops"][:10]:
        A(f"| {h['hop']} | {h['n']:,} | {100 * h['resp_frac']:.1f} % | {100 * h['cum_share']:.1f} % |")
    A("\n## What crosses between organs and blood (PAH closed)\n")
    A("| Blood pool | Σ over organs of the exchange change |")
    A("|---|---|")
    for c in R["carriers"][:15]:
        A(f"| {c['met']} | {c['abs_sum']:.3f} |")
    A("\n## The body's boundary (PAH closed): largest changes in diet, urine, faeces, air and sweat\n")
    A("| Reaction | Reference | Change |")
    A("|---|---|---|")
    for b in R["boundary"][:16]:
        A(f"| `{b['rxn']}` | {b['ref']:.4f} | {b['delta']:+.4f} |")
    A("\n## Largest internal changes (PAH closed)\n")
    A("| Reaction | Reference | Change | Hops |")
    A("|---|---|---|---|")
    for t in R["top_reactions"][:25]:
        A(f"| `{t['rxn']}` | {t['ref']:.4f} | {t['delta']:+.4f} | {t['hop']} |")
    S = R["similarity"]
    nm = [x.replace("_open", "") for x in S["names"]]
    k = nm.index("PAH_r0")
    A("\n## Which defects propagate like PAH (cosine of the fields with PAH closed)\n")
    A("| Field | Cosine |")
    A("|---|---|")
    for j in np.argsort(-np.array(S["cos"][k])):
        if j != k:
            A(f"| {nm[j]} | {S['cos'][k][j]:.3f} |")
    if "scores" in R:
        sc = R["scores"]
        A("\n## The network\n")
        A(f"Pre- + mid-trained 12-layer StoichNet with a per-reaction head, fine-tuned for {sc['steps']:,} steps on "
          f"the whole-body graph. Held out: the organs {', '.join(sc['held_organs'])}, and the PAH dose r = 0.116. "
          "Scores are on the signed-log deviation; skill 0 is the guess 'nothing changes'.\n")
        A("| Field | In training | Network skill | AUROC | Sign right | Same reaction elsewhere: skill | AUROC | "
          "Sign right | Hops AUROC |")
        A("|---|---|---|---|---|---|---|---|---|")
        for name, r in sc["fields"].items():
            A(f"| {name.replace('_open', '')} | {'yes' if r['train_field'] else 'no'} | {r['network']['skill']:.3f} | "
              f"{r['network']['auroc']:.3f} | {100 * r['network']['sign']:.0f} % | {r['copy']['skill']:.3f} | "
              f"{r['copy']['auroc']:.3f} | {100 * r['copy']['sign']:.0f} % | {r['hops']['auroc']:.3f} |")
        A("\nTrained organs, same fields (how well the network fits what it saw):\n")
        A("| Field | Skill | AUROC | Sign right |")
        A("|---|---|---|---|")
        for name, r in sc["fields"].items():
            q = r["network_train_organs"]
            A(f"| {name.replace('_open', '')} | {q['skill']:.3f} | {q['auroc']:.3f} | {100 * q['sign']:.0f} % |")
        for name, r in sc["fields"].items():
            if "dose_interpolation_all" in r:
                A(f"\nHeld-out dose ({name.replace('_open', '')}), every organ: network skill "
                  f"{r['network_all']['skill']:.3f}; straight-line interpolation between the neighbouring doses "
                  f"{r['dose_interpolation_all']['skill']:.3f}.")
    if "scores_rand" in R:
        sr = R["scores_rand"]
        A(f"\n## Second training: 20 % of reactions hidden at random, every organ seen ({sr['steps']:,} steps)\n")
        A("| Field | In training | Network skill | AUROC | Sign right | Same reaction elsewhere: skill | AUROC | "
          "Sign right |")
        A("|---|---|---|---|---|---|---|---|")
        for name, r in sr["fields"].items():
            A(f"| {name.replace('_open', '')} | {'yes' if r['train_field'] else 'no'} | {r['network']['skill']:.3f} | "
              f"{r['network']['auroc']:.3f} | {100 * r['network']['sign']:.0f} % | {r['copy']['skill']:.3f} | "
              f"{r['copy']['auroc']:.3f} | {100 * r['copy']['sign']:.0f} % |")
    if "unseen" in R:
        A("\n## Genes the network never saw (solved while it trained), every organ\n")
        A("| Gene | ‖Δ‖ | Network skill | AUROC | Sign right | Mean training field: skill | AUROC | Sign right | "
          "Hops AUROC |")
        A("|---|---|---|---|---|---|---|---|---|")
        for name, r in R["unseen"].items():
            A(f"| {name.split('_')[0]} | {r['l2']:.2f} | {r['network']['skill']:.3f} | {r['network']['auroc']:.3f} | "
              f"{100 * r['network']['sign']:.0f} % | {r['mean_field']['skill']:.3f} | "
              f"{r['mean_abs_field']['auroc']:.3f} | {100 * r['mean_field']['sign']:.0f} % | {r['hops']['auroc']:.3f} |")
    if "carriers_network" in R:
        c = R["carriers_network"]
        A("\n## Carriers according to the network\n")
        A("One blood pool at a time is held at its healthy state in every layer; the effect is the share of the "
          f"predicted far-organ field that changes. Rank correlation with the exact exchange change: **{c['rho']:.2f}**.\n")
        A("| Blood pool | Network effect | Exact Σ exchange change |")
        A("|---|---|---|")
        for t in c["top"][:12]:
            A(f"| {t['met']} | {t['effect']:.4f} | {t['exact']:.3f} |")
    if "wave" in R:
        A(f"\nOrgan by organ, the size of the network's last-layer state shift against the exact deviation per "
          f"reaction: rank correlation **{R['wave']['rho_last_layer_vs_exact']:.2f}**.")
    reading = OUT / "READING.md"
    if reading.exists():
        A("\n" + reading.read_text())
    (OUT / "NOTE.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    report()
