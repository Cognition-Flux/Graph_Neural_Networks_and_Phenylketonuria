"""Interpretability and explainability programme (X12, X14), scored against exact LP ground truth (L4, L6).

Explanations are attributions over the reaction gates t_r (1 open, 0 closed): closing r in the model input is the
same operation as closing r in the LP, so every method is checked against Delta s_r = s(g) - s(g + r).
"""

from __future__ import annotations

import json
import re
from typing import Any

import numpy as np
import torch
import torch.nn as nn

from .. import metrics as M
from ..baselines import rwr
from ..models.stoichnet import Cond, StoichNet
from ..train.common import conditions, defect_specs, predict_atlas

DEVICE = "cuda"

SUPERCLASS_RULES = [
    ("Transport", r"transport|exchange|demand|sink"),
    ("Energy", r"oxidative phosphorylation|citric acid|tca|electron"),
    ("Lipid", r"fatty|lipid|glycerophospho|sphingo|cholesterol|steroid|bile|eicosanoid|triacylglycerol|carnitine|"
              r"phosphatidyl|ceramide|leukotriene|prostaglandin|terpen|squalene|keratan|chondroitin|heparan"),
    ("Amino acid", r"amino|urea|glycine|serine|threonine|lysine|tryptophan|tyrosine|phenylalanine|methionine|cysteine|"
                   r"valine|leucine|isoleucine|histidine|proline|glutamate|arginine|alanine|aspartate|glutathione|taurine|"
                   r"beta-alanine|d-alanine"),
    ("Nucleotide", r"purine|pyrimidine|nucleotide|salvage"),
    ("Carbohydrate", r"glycoly|gluconeo|pentose|fructose|mannose|galactose|starch|sucrose|pyruvate|propanoate|butanoate|"
                     r"glyoxylate|inositol|aminosugar|amino sugar|n-glycan|o-glycan|blood group|glycosphingo|hyaluronan"),
    ("Cofactor & vitamin", r"vitamin|folate|coa|heme|porphyrin|biopterin|ubiquinone|nad|riboflavin|thiamine|pyridoxine|"
                           r"biotin|cobalamin|retinol|tetrahydro"),
]
SUPERCLASSES = [k for k, _ in SUPERCLASS_RULES] + ["Other"]


def superclass(subsystem: str) -> str:
    s = (subsystem or "").lower()
    for name, pat in SUPERCLASS_RULES:
        if re.search(pat, s):
            return name
    return "Other"


def _auroc(score: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(score)
    score, y = score[ok], y[ok]
    if y.min() == y.max():
        return np.nan
    order = np.argsort(score, kind="stable")
    ranks = np.empty(len(score))
    ranks[order] = np.arange(1, len(score) + 1)
    npos = y.sum()
    return float((ranks[y == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(y) - npos)))


def _recall_at(score: np.ndarray, y: np.ndarray, k: int) -> float:
    if y.sum() == 0:
        return np.nan
    top = np.argsort(-np.nan_to_num(score, nan=-np.inf), kind="stable")[:k]
    return float(y[top].sum() / y.sum())


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.stats import spearmanr
    ok = np.isfinite(a) & np.isfinite(b)
    return float(spearmanr(a[ok], b[ok]).statistic) if ok.sum() > 3 else np.nan


class PairCtx:
    """One explanation pair: defect i, marker column a; both arms as a batch of two conditions."""

    def __init__(self, atlas, graph, i: int, a: int):
        self.i, self.a = i, a
        self.specs = defect_specs(atlas.defects, [i])
        self.graph = graph
        self.out = torch.as_tensor(atlas.markers[[a]], device=DEVICE)

    def cond(self, gate: torch.Tensor | None = None, extra_closed: list[int] | None = None) -> Cond:
        specs = [dict(s) for s in self.specs]
        if extra_closed:
            for s in specs:
                s["extra_closed"] = list(extra_closed)
        c = conditions(specs, self.graph["n_rxn"], DEVICE)
        if gate is not None:
            c.gate = c.gate * gate[:, None]
        return c

    def shift(self, model, cond: Cond) -> torch.Tensor:
        y = model(self.graph, cond, self.out)            # (1, 2): healthy, defect
        return y[0, 1] - y[0, 0]


def gate_gradients(model, pc: PairCtx) -> np.ndarray:
    """d s_hat / d t_r with all gates at 1; the first-order closure effect is -grad."""
    gate = torch.ones(pc.graph["n_rxn"], device=DEVICE, requires_grad=True)
    s = pc.shift(model, pc.cond(gate))
    (g,) = torch.autograd.grad(s, gate)
    return g.detach().cpu().numpy()


def integrated_gradients(model, pc: PairCtx, steps: int = 32) -> np.ndarray:
    """IG over the gates on the straight path from all-closed (baseline) to all-open; attribution per reaction."""
    total = torch.zeros(pc.graph["n_rxn"], device=DEVICE)
    for k in range(1, steps + 1):
        alpha = k / steps
        gate = torch.full((pc.graph["n_rxn"],), alpha, device=DEVICE, requires_grad=True)
        s = pc.shift(model, pc.cond(gate))
        (g,) = torch.autograd.grad(s, gate)
        total += g
    return (total / steps).detach().cpu().numpy()


@torch.no_grad()
def occlusion(model, pc: PairCtx, cands: np.ndarray, base: float, batch: int = 32) -> np.ndarray:
    """Model counterfactual: s_hat(g) - s_hat(g + r) for each candidate r (both arms closed jointly)."""
    out = np.empty(len(cands))
    for k in range(0, len(cands), batch // 2):
        part = cands[k:k + batch // 2]
        specs = []
        for r in part:
            for s in pc.specs:
                specs.append({**s, "extra_closed": [int(r)]})
        c = conditions(specs, pc.graph["n_rxn"], DEVICE)
        y = model(pc.graph, c, pc.out)[0]
        sh = (y[1::2] - y[0::2]).float().cpu().numpy()
        out[k:k + len(part)] = base - sh
    return out


def counterfactual_mask(model, pc: PairCtx, steps: int = 200, lam: float = 0.02) -> np.ndarray:
    """GNNExplainer-style objective, counterfactual form: a sparse set of closures that moves s_hat the most.
    Returns 1 - t_r (how strongly each reaction is closed by the optimised mask)."""
    m = torch.full((pc.graph["n_rxn"],), 4.0, device=DEVICE, requires_grad=True)
    opt = torch.optim.Adam([m], lr=0.1)
    with torch.no_grad():
        s0 = pc.shift(model, pc.cond()).detach()
    for _ in range(steps):
        t = torch.sigmoid(m)
        s = pc.shift(model, pc.cond(t))
        loss = -(s - s0).abs() + lam * (1 - t).sum()
        opt.zero_grad()
        loss.backward()
        opt.step()
    return (1 - torch.sigmoid(m)).detach().cpu().numpy()


def ppr_scores(S, sources: list[int]) -> np.ndarray:
    from pku_wbm.screen import perturb
    adj = perturb.reaction_adjacency(S, perturb.currency_metabolites(S))
    P0 = np.zeros((S.shape[1], 1))
    P0[sources, 0] = 1 / len(sources)
    return rwr(adj, P0)[:, 0]


def score_method(attr: np.ndarray, truth: np.ndarray, infeasible: np.ndarray, kinds: np.ndarray, thr: float) -> dict:
    """AUROC / recall of |attr| for |truth| >= thr on the near candidates (infeasible excluded; sensitivity: positive)."""
    near = kinds == "near"
    ok = near & ~infeasible
    y = (np.abs(truth) >= thr).astype(float)
    res = {"auroc": _auroc(np.abs(attr[ok]), y[ok]), "recall10": _recall_at(np.abs(attr[ok]), y[ok], 10),
           "recall30": _recall_at(np.abs(attr[ok]), y[ok], 30)}
    ys = np.where(infeasible, 1.0, y)
    res["auroc_infeasible_positive"] = _auroc(np.abs(attr[near]), ys[near])
    rnd = kinds == "random"
    if rnd.any():
        okr = rnd & ~infeasible
        res["auroc_random_candidates"] = _auroc(np.abs(attr[okr]), y[okr])
    return res


def explain(ctx, models: dict[str, nn.Module], untrained: nn.Module, gat: nn.Module | None) -> dict[str, Any]:
    at, g = ctx.atlas(), ctx.tg()
    l4 = np.load(ctx.run / "l4.npz")
    pairs = json.loads((ctx.run / "l4_pairs.json").read_text())["pairs"]
    thr = ctx.cfg["evaluation"]["explanation_delta"]
    s_true = at.d - at.h
    rng = np.random.default_rng(ctx.cfg["seed"] + 41)
    report, store = {"pairs": []}, {}
    for p, (i, a) in enumerate(pairs):
        sel = l4["pair"] == p
        cands = l4["candidate"][sel]
        kinds = l4["kind"][sel]
        dh, dd = l4["h"][sel], l4["d"][sel]
        infeas = (l4["prov_h"][sel] == 4) | (l4["prov_d"][sel] == 4)
        truth = s_true[i, a] - (dd - dh)
        pc = PairCtx(at, g, i, a)
        rec: dict[str, Any] = {"pair": p, "defect": int(i), "marker": at.marker_mets[a], "n_cand": int(len(cands)),
                               "n_pos": int(((np.abs(truth) >= thr) & ~infeas & (kinds == "near")).sum()),
                               "n_infeasible": int(infeas.sum()), "methods": {}}
        attrs = {}
        for name, model in {**models, "untrained": untrained}.items():
            model.eval()
            grad = gate_gradients(model, pc)
            attrs[f"gradxinput_{name}"] = -grad[cands]
            if name == "s0":
                attrs["saliency_s0"] = np.abs(grad[cands])
                attrs["ig_s0"] = integrated_gradients(model, pc)[cands]
                with torch.no_grad():
                    base = float(pc.shift(model, pc.cond()))
                sub = rng.choice(len(cands), size=min(200, len(cands)), replace=False)
                occ = np.full(len(cands), np.nan)
                occ[sub] = occlusion(model, pc, cands[sub], base)
                attrs["occlusion_s0"] = occ
                rec["truth_row"] = {"auroc": _auroc(np.abs(occ[sub][~infeas[sub]]), (np.abs(truth[sub][~infeas[sub]]) >= thr).astype(float)),
                                    "spearman_responders": _spearman(occ[sub][(np.abs(truth[sub]) >= thr) & ~infeas[sub]],
                                                                     truth[sub][(np.abs(truth[sub]) >= thr) & ~infeas[sub]])}
                if p < 10:
                    attrs["cfmask_s0"] = counterfactual_mask(model, pc)[cands]
        ppr = ppr_scores(ctx.g().S, list(at.defects[i]["rxns"]) + [int(at.markers[a])])
        deg = np.diff(ctx.g().S.tocsc().indptr)
        attrs["topology_ppr"] = ppr[cands]
        attrs["topology_degree"] = deg[cands].astype(float)
        attrs["random"] = rng.random(len(cands))
        attrs["lp_truth"] = np.abs(truth)
        attrs["inverse"] = -np.abs(truth)
        if gat is not None:
            attrs["attention_gatv2"] = attention_scores(gat, ctx, pc)[cands]
        for k, v in attrs.items():
            rec["methods"][k] = score_method(v, truth, infeas, kinds, thr)
        top = {name: set(cands[np.argsort(-np.abs(attrs[f"gradxinput_{name}"]))[:30]]) for name in models}
        names = list(top)
        jac = [len(top[x] & top[y]) / len(top[x] | top[y]) for k, x in enumerate(names) for y in names[k + 1:]]
        rec["top30_jaccard"] = float(np.mean(jac)) if jac else np.nan
        report["pairs"].append(rec)
        store[p] = {"cands": cands, "truth": truth, "infeasible": infeas, "kinds": kinds,
                    **{k: v for k, v in attrs.items() if k in ("gradxinput_s0", "ig_s0", "occlusion_s0", "cfmask_s0", "topology_ppr")}}
        ctx.log(f"interpret pair {p} ({at.marker_mets[a]} | defect {i}): truth-row AUROC {rec['truth_row']['auroc']:.3f}, "
                f"grad x input AUROC {rec['methods']['gradxinput_s0']['auroc']:.3f}, PPR {rec['methods']['topology_ppr']['auroc']:.3f}")
    return report, store


def attention_scores(gat, ctx, pc: PairCtx) -> np.ndarray:
    """Attention mass flowing into each reaction node over all layers (defect arm copy)."""
    with torch.no_grad():
        gat(pc.graph, pc.cond(), pc.out, keep_attention=True)
    n, m = pc.graph["n_rxn"], pc.graph["n_met"]
    N = n + m
    score = torch.zeros(n, device=DEVICE)
    for ei, att in gat.attention:
        dst = ei[1]
        keep = (dst >= N) & (dst < N + n)          # second copy (defect arm), reaction nodes
        score.index_add_(0, dst[keep] - N, att[keep].float())
    return score.cpu().numpy()


# ---------------------------------------------------------------- mechanistic analyses

@torch.no_grad()
def hidden_states(model: StoichNet, graph, specs: list[dict]) -> tuple[list[torch.Tensor], list[torch.Tensor]]:
    """Per-layer reaction and metabolite states (layer 0 = encoder) for a list of condition specs."""
    hm_all: list[torch.Tensor] = []

    def keep(li, hr, hm):
        hm_all.append(hm.detach())
        return hr, hm

    cond = conditions(specs, graph["n_rxn"], DEVICE)
    _, hidden, hm_last = model(graph, cond, torch.zeros(1, dtype=torch.long, device=DEVICE), return_hidden=True, patch=keep)
    return [h.detach() for h in hidden], hm_all


def probes(ctx, model: StoichNet, tag: str) -> dict[str, list[float]]:
    from sklearn.linear_model import LogisticRegression, RidgeCV
    from sklearn.model_selection import cross_val_score
    l6 = np.load(ctx.run / "l6.npz")
    fin = np.isfinite(l6["fva_min"]) & np.isfinite(l6["fva_max"])
    rng_ = np.log1p(np.where(fin, l6["fva_max"] - l6["fva_min"], 0))
    ko = 1 - np.nan_to_num(l6["ko_growth"], nan=1.0)
    blocked = l6["blocked"].astype(int)
    hidden, _ = hidden_states(model, ctx.tg(), [{"rxns": [], "arm": 1}])
    rs = np.random.default_rng(0).choice(ctx.g().n_rxns, 4000, replace=False)
    out = {"fva_range_r2": [], "ko_effect_r2": [], "blocked_auroc": [], "unbounded_auroc": []}
    for h in hidden:
        X = h[:, 0].float().cpu().numpy()[rs]
        r1 = fin[rs]
        out["fva_range_r2"].append(float(np.mean(cross_val_score(RidgeCV(alphas=[0.1, 1, 10, 100]), X[r1], rng_[rs][r1], cv=5, scoring="r2"))))
        out["ko_effect_r2"].append(float(np.mean(cross_val_score(RidgeCV(alphas=[0.1, 1, 10, 100]), X, ko[rs], cv=5, scoring="r2"))))
        for key, yy in (("blocked_auroc", blocked[rs]), ("unbounded_auroc", (~fin[rs]).astype(int))):
            if yy.min() == yy.max():
                out[key].append(np.nan)
                continue
            out[key].append(float(np.mean(cross_val_score(LogisticRegression(max_iter=2000, C=1.0), X, yy, cv=5, scoring="roc_auc"))))
    ctx.log(f"probes {tag}: FVA-range R2 by layer {np.round(out['fva_range_r2'], 3).tolist()}")
    return out


def logit_lens(ctx, model: StoichNet) -> dict[str, Any]:
    """Tuned lens: a ridge readout per layer from marker-node states to (h, d); validation residual skill per layer,
    and the PAH Phe-family shift as read out at every layer."""
    from sklearn.linear_model import Ridge
    at, g = ctx.atlas(), ctx.tg()
    tr = list(np.random.default_rng(1).choice(at.sets["train"], size=min(120, len(at.sets["train"])), replace=False))
    va = at.sets["val"]
    pah = ctx.split_named("PAH")

    def feats(rows):
        Hs = None
        for k in range(0, len(rows), 8):
            hidden, _ = hidden_states(model, g, defect_specs(at.defects, rows[k:k + 8]))
            Z = [h[at.markers].float().cpu().numpy() for h in hidden]            # (K, 2b, d) per layer
            Hs = Z if Hs is None else [np.concatenate([x, z], 1) for x, z in zip(Hs, Z)]
        return Hs

    Ftr, Fva, Fp = feats(tr), feats(list(va)), feats([pah])
    K = len(at.markers)
    skill, pah_shift = [], []
    col = {m: a for a, m in enumerate(at.marker_mets)}
    fam = [col[x] for x in ctx.cfg["markers"]["pku_family"] if x in col]
    for Ztr, Zva, Zp in zip(Ftr, Fva, Fp):
        def xy(Z, rows):
            X = Z.transpose(1, 0, 2).reshape(-1, Z.shape[-1])                   # (2b*K, d)
            Y = np.empty((len(rows) * 2, K))
            Y[0::2], Y[1::2] = at.h[rows], at.d[rows]
            return X, Y.reshape(-1)
        Xtr, ytr = xy(Ztr, tr)
        reg = Ridge(alpha=1.0).fit(np.c_[Xtr, np.tile(np.eye(K), (2 * len(tr), 1))], ytr)
        def pred(Z, rows):
            X = Z.transpose(1, 0, 2).reshape(-1, Z.shape[-1])
            P = reg.predict(np.c_[X, np.tile(np.eye(K), (2 * len(rows), 1))]).reshape(2 * len(rows), K)
            return P[0::2], P[1::2]
        hh, dd = pred(Zva, list(va))
        from ..train.common import val_metrics
        skill.append(val_metrics(at.h[va], at.d[va], hh, dd, at.c)["residual_skill"])
        ph, pd_ = pred(Zp, [pah])
        pah_shift.append(float(np.mean((pd_ - ph)[0, fam])))
    ctx.log(f"logit lens: val residual skill by layer {np.round(skill, 3).tolist()}")
    return {"val_skill": skill, "pah_family_shift": pah_shift, "true_pah_family_shift": float(np.mean((at.d - at.h)[pah, fam]))}


def node_classes(ctx, i_def: int) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """(reaction indices, metabolite indices) per node class for patching."""
    g = ctx.g()
    mets = g.mets
    phe = np.array([k for k, x in enumerate(mets) if re.match(r"(phe_L|tyr_L|phpyr|phlac|pac|pheacgln|2hyoxplac|34hpp|34hpl|4hphac)_", x)])
    pter = np.array([k for k, x in enumerate(mets) if re.match(r"(thbpt|dhbpt|thbpt4acam|CE2705|HC01361|ahdt)", x)])
    deg = np.diff(g.S.tocsr().indptr)
    cur = np.argsort(-deg)[:25]
    R = np.array(ctx.atlas().defects[i_def]["rxns"])
    near_r = np.unique(np.concatenate([g.S.tocsr()[phe].indices, g.S.tocsr()[pter].indices]))
    return {"defect reactions": (R, np.array([], int)), "Phe/Tyr metabolites": (np.array([], int), phe),
            "pterins": (np.array([], int), pter), "currency metabolites": (np.array([], int), cur),
            "Phe/Tyr/pterin reactions": (np.setdiff1d(near_r, R), np.array([], int))}


@torch.no_grad()
def patching(ctx, model: StoichNet) -> dict[str, Any]:
    """Healthy-arm activations patched into the PAH defect-arm run, by layer x node class: the fraction of the
    model's predicted Phe-family shift that each patch removes."""
    at, g = ctx.atlas(), ctx.tg()
    pah = ctx.split_named("PAH")
    col = {m: a for a, m in enumerate(at.marker_mets)}
    fam = torch.as_tensor([col[x] for x in ctx.cfg["markers"]["pku_family"] if x in col], device=DEVICE)
    out = torch.as_tensor(at.markers, device=DEVICE)
    specs = defect_specs(at.defects, [pah])
    healthy_h, healthy_m = hidden_states(model, g, [specs[0]])
    c_def = conditions([specs[1]], g["n_rxn"], DEVICE)
    c_h = conditions([specs[0]], g["n_rxn"], DEVICE)
    y_h = model(g, c_h, out)[fam, 0].mean()
    y_d = model(g, c_def, out)[fam, 0].mean()
    total = float(y_d - y_h)
    classes = node_classes(ctx, pah)
    L = len(model.layers)
    grid = np.zeros((L, len(classes)))
    for li in range(L):
        for ci, (name, (rx, mt)) in enumerate(classes.items()):
            rx_t = torch.as_tensor(rx, device=DEVICE, dtype=torch.long)
            mt_t = torch.as_tensor(mt, device=DEVICE, dtype=torch.long)

            def patch(l, hr, hm, li=li, rx_t=rx_t, mt_t=mt_t):
                if l == li:
                    hr = hr.clone()
                    hm = hm.clone()
                    if len(rx_t):
                        hr[rx_t] = healthy_h[l + 1][rx_t]
                    if len(mt_t):
                        hm[mt_t] = healthy_m[l][mt_t]
                return hr, hm

            yp = model(g, c_def, out, patch=patch)[fam, 0].mean()
            grid[li, ci] = float((y_d - yp) / total) if abs(total) > 1e-6 else np.nan
    ctx.log(f"patching: predicted PAH Phe-family shift {total:.3f}; strongest cell {np.nanmax(grid):.3f}")
    return {"grid": grid.tolist(), "classes": list(classes), "total_shift": total}


def sae(ctx, model: StoichNet, n_features: int = 512, l1: float = 1e-3, steps: int = 2000) -> dict[str, Any]:
    """Sparse autoencoder on final-layer reaction states over 200 conditions; features annotated by super-class
    enrichment and correlation with LP quantities."""
    at, g = ctx.atlas(), ctx.tg()
    rows = list(np.random.default_rng(2).choice(at.sets["train"], size=min(100, len(at.sets["train"])), replace=False))
    acts = []
    for k in range(0, len(rows), 8):
        hidden, _ = hidden_states(model, g, defect_specs(at.defects, rows[k:k + 8]))
        acts.append(hidden[-1].float())
    A = torch.cat(acts, 1)                                     # (n_rxn, conditions, d)
    n, C, d = A.shape
    X = A.reshape(-1, d)
    mu, sd = X.mean(0), X.std(0) + 1e-6
    Xn = (X - mu) / sd
    enc, dec = nn.Linear(d, n_features).to(DEVICE), nn.Linear(n_features, d).to(DEVICE)
    opt = torch.optim.Adam(list(enc.parameters()) + list(dec.parameters()), lr=1e-3)
    gen = torch.Generator(device=DEVICE).manual_seed(0)
    with torch.enable_grad():
        for _ in range(steps):
            idx = torch.randint(0, Xn.shape[0], (8192,), device=DEVICE, generator=gen)
            x = Xn[idx]
            f = torch.relu(enc(x))
            loss = ((dec(f) - x) ** 2).mean() + l1 * f.abs().sum(1).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
    with torch.no_grad():
        F_ = torch.relu(enc(Xn)).reshape(n, C, n_features).mean(1).cpu().numpy()    # (n_rxn, features)
        recon = float(1 - ((dec(torch.relu(enc(Xn))) - Xn) ** 2).mean() / Xn.var(0).mean())
    sc = np.array([superclass(s) for s in ctx.g().rxn_subsystem])
    base = {k: float((sc == k).mean()) for k in SUPERCLASSES}
    l6 = np.load(ctx.run / "l6.npz")
    ko = 1 - np.nan_to_num(l6["ko_growth"], nan=1.0)
    feats = []
    alive = np.flatnonzero(F_.max(0) > 1e-6)
    for j in alive:
        top = np.argsort(-F_[:, j])[:50]
        cnt = {k: float((sc[top] == k).mean()) for k in SUPERCLASSES}
        best = max(cnt, key=lambda k: cnt[k] / max(base[k], 1e-6))
        feats.append({"feature": int(j), "top_superclass": best, "enrichment": cnt[best] / max(base[best], 1e-6),
                      "share": cnt[best], "ko_corr": float(np.corrcoef(F_[:, j], ko)[0, 1]) if F_[:, j].std() > 0 else np.nan,
                      "top_reactions": [ctx.g().rxns[t] for t in top[:8]]})
    feats.sort(key=lambda f: -f["enrichment"])
    ctx.log(f"SAE: {len(alive)}/{n_features} live features, reconstruction R2 {recon:.3f}")
    return {"live": int(len(alive)), "n_features": n_features, "recon_r2": recon, "features": feats[:40],
            "superclass_base": base}


def linear_cka(X: np.ndarray, Y: np.ndarray) -> float:
    X = X - X.mean(0)
    Y = Y - Y.mean(0)
    hsic = np.linalg.norm(X.T @ Y) ** 2
    return float(hsic / (np.linalg.norm(X.T @ X) * np.linalg.norm(Y.T @ Y) + 1e-12))


def cka_grid(ctx, a: StoichNet, b: StoichNet) -> list[list[float]]:
    rs = np.random.default_rng(3).choice(ctx.g().n_rxns, 3000, replace=False)
    ha, _ = hidden_states(a, ctx.tg(), [{"rxns": [], "arm": 1}])
    hb, _ = hidden_states(b, ctx.tg(), [{"rxns": [], "arm": 1}])
    A = [h[rs, 0].float().cpu().numpy() for h in ha]
    B = [h[rs, 0].float().cpu().numpy() for h in hb]
    return [[linear_cka(x, y) for y in B] for x in A]
