"""Flux-free test: can a graph neural network find the known signals of phenylketonuria from the graph alone?

No flux, no bounds, no solver anywhere. The network reads two graphs of the infant whole body, healthy and with the
PAH reactions removed (their links deleted from the stoichiometric graph), with shared weights. A bias-free head
scores only the per-metabolite difference of the two final states, so a metabolite whose state does not change scores
exactly 0. Supervision: the clinically known direction of change of the PKU signals. Test: markers held out by
molecule (4 folds), each ranked among all 60,436 metabolites, against flux-free baselines.

    uv run --no-sync python flux_free.py run        # GPU, about 25 min
    uv run --no-sync python flux_free.py report     # tables and NOTE.md

Outputs: $PKU_WBM_DATA/poc/flux_free_2026-12-07/.
"""

from __future__ import annotations

import dataclasses
import json
import math
import os
import pickle
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

DATA = Path(os.environ.get("PKU_WBM_DATA", "~/data/pku_infant_wbm")).expanduser()
RUN = DATA / "poc" / "programme_2026-12-06"
FIELDS = DATA / "poc" / "pah_fields_2026-12-07"
OUT = DATA / "poc" / "flux_free_2026-12-07"

# known direction of change in untreated phenylketonuria (van Spronsen et al. 2021; Blau et al. 2010)
MARKERS = [  # (metabolite node, direction, molecule group, label)
    ("phe_L[bc]", +1, "phe", "phenylalanine, blood"),
    ("phe_L[csf]", +1, "phe", "phenylalanine, CSF"),
    ("phpyr[u]", +1, "phpyr", "phenylpyruvate, urine"),
    ("phlac[u]", +1, "phlac", "phenyllactate, urine"),
    ("pac[u]", +1, "pac", "phenylacetate, urine"),
    ("pheacgln[u]", +1, "pheacgln", "phenylacetylglutamine, urine"),
    ("2hyoxplac[u]", +1, "2hyoxplac", "2-hydroxyphenylacetate, urine"),
    ("tyr_L[bc]", -1, "tyr", "tyrosine, blood"),
    ("Brain_dopa[c]", -1, "dopa", "dopamine, brain"),
    ("Brain_srtn[c]", -1, "srtn", "serotonin, brain"),
    ("Brain_nrpphr[c]", -1, "nrpphr", "norepinephrine, brain"),
    ("5hoxindoa[csf]", -1, "5hiaa", "5-HIAA, CSF"),
    ("homoval[bc]", -1, "hva", "homovanillate, blood"),
    ("Skin_melanin[c]", -1, "melanin", "melanin, skin"),
]
FLUX_FREE_ZERO = ["lb_-inf", "lb_0", "lb_capped", "ub_+inf", "ub_0", "ub_capped", "reversible", "marker", "log1p_W"]
HUB_DEG = 60


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------------------------------------------------------------- graphs and baselines

def graphs():
    from pah_fields_train import wb_graph
    g, cb = wb_graph()
    Xr = g.Xr.copy()
    for nm in FLUX_FREE_ZERO:
        Xr[:, g.xr_names.index(nm)] = 0.0
    pah = next(x for x in json.loads((FIELDS / "genes.json").read_text()) if x["name"] == "PAH")
    R = np.array(pah["rxns"], int)
    S = sp.csc_matrix(g.S, copy=True)
    for j in R:
        S.data[S.indptr[j]:S.indptr[j + 1]] = 0.0
    S.eliminate_zeros()
    g_h = dataclasses.replace(g, Xr=Xr)
    g_k = dataclasses.replace(g, Xr=Xr, S=S)
    return g_h, g_k, R


def _bipartite(S: sp.csc_matrix):
    B = (sp.csr_matrix(S) != 0).astype(np.float32)
    deg = np.asarray(B.sum(1)).ravel()
    hub = deg > HUB_DEG
    B = sp.diags((~hub).astype(np.float32)) @ B
    return B.tocsr(), hub


def met_hops(S, R, max_hops: int = 40) -> np.ndarray:
    """Metabolite distance from the PAH reactions on the bipartite graph (hub metabolites do not relay)."""
    B, hub = _bipartite(S)
    BT = B.T.tocsr()
    n_m, n_r = B.shape
    dm = np.full(n_m, 10 ** 6)
    fr = np.zeros(n_r, np.float32)
    fr[R] = 1
    seen_r = fr > 0
    for h in range(1, max_hops + 1):
        m_new = (B @ fr > 0) & (dm == 10 ** 6)
        dm[m_new] = 2 * h - 1
        r_next = (BT @ m_new.astype(np.float32) > 0) & ~seen_r
        if not r_next.any():
            break
        seen_r |= r_next
        fr = r_next.astype(np.float32)
    return dm


def ppr(S, R, alpha: float = 0.25, iters: int = 60) -> np.ndarray:
    """Personalised PageRank from the PAH reactions on the bipartite graph (hubs removed); metabolite scores."""
    B, _ = _bipartite(S)
    n_m, n_r = B.shape
    A = sp.bmat([[None, B], [B.T, None]]).tocsr()
    d = np.asarray(A.sum(1)).ravel()
    P = sp.diags(1 / np.maximum(d, 1)) @ A
    PT = P.T.tocsr()
    e = np.zeros(n_m + n_r)
    e[n_m + R] = 1 / len(R)
    x = e.copy()
    for _ in range(iters):
        x = alpha * e + (1 - alpha) * (PT @ x)
    return x[:n_m]


def ppr_from(S, seeds_m, alpha: float = 0.25, iters: int = 60) -> np.ndarray:
    """Personalised PageRank from a set of metabolites on the hub-free bipartite graph; metabolite scores."""
    B, _ = _bipartite(S)
    n_m, n_r = B.shape
    A = sp.bmat([[None, B], [B.T, None]]).tocsr()
    d = np.asarray(A.sum(1)).ravel()
    PT = (sp.diags(1 / np.maximum(d, 1)) @ A).T.tocsr()
    e = np.zeros(n_m + n_r)
    e[seeds_m] = 1 / len(seeds_m)
    x = e.copy()
    for _ in range(iters):
        x = alpha * e + (1 - alpha) * (PT @ x)
    return x[:n_m]


def side_sign(S, R, mets) -> np.ndarray:
    """Substrate side builds up, product side runs short: +1 where PageRank seeded on PAH's substrate (every organ
    copy of phenylalanine it uses) exceeds PageRank seeded on its product (tyrosine), -1 otherwise."""
    sub, pro = [], []
    for j in R:
        c = S[:, [j]].tocoo()
        for r_, v in zip(c.row, c.data):
            if mets[r_].endswith("phe_L[c]") and v < 0:
                sub.append(r_)
            if mets[r_].endswith("tyr_L[c]") and v > 0:
                pro.append(r_)
    return np.sign(ppr_from(S, np.unique(sub)) - ppr_from(S, np.unique(pro)))


def pct(score: np.ndarray, i: int, pool: np.ndarray) -> float:
    """Percentile of node i's score among the pool (1.0 = ranked first), ties counted half."""
    s = score[pool]
    return float((s < score[i]).mean() + 0.5 * (s == score[i]).mean())


# ---------------------------------------------------------------- the network

def build(init: str, device: str):
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_wbm.screen.stages import load_cfg
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=OUT / "gpu.log")
    torch.manual_seed(0)
    m = PG.make_model(ctx, "stoichnet", PG.backbone_hp(ctx.cfg), n_out=1)
    if init == "stage1":
        PG.load_backbone(m, RUN / "gpu" / "pretrain" / "backbone.pt")
    head = nn.Sequential(nn.Linear(64, 64, bias=False), nn.GELU(), nn.Linear(64, 1, bias=False)).to(device)
    return m, head


def diff_scores(model, head, tg_h, tg_k, device, patch_k=None, grad_h: bool = True):
    """(score per metabolite, z) where z is the per-metabolite change of the final state, healthy -> knocked out,
    beyond the shift every node shares; the head has no bias, so z = 0 scores 0."""
    import torch
    from pku_poc.train.common import conditions
    cond = conditions([dict(rxns=[], arm=0, level=0.0, s=1.0)], tg_h["n_rxn"], device)
    out = torch.as_tensor([0], device=device)
    with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        with torch.set_grad_enabled(grad_h):
            _, _, hm_h = model(tg_h, cond, out, return_hidden=True)
        _, _, hm_k = model(tg_k, cond, out, return_hidden=True, patch=patch_k)
    z = (hm_k.float() - hm_h.float())[:, 0, :]
    z = z - z.median(0).values
    with torch.autocast(device_type="cuda", dtype=torch.bfloat16, enabled=False):
        s = head(z * 30.0).squeeze(-1)
    return s, z


def train_one(init: str, train_idx, signs, tg_h, tg_k, n_met, device, steps: int = 120, seed: int = 0):
    import torch
    rng = np.random.default_rng(seed)
    model, head = build(init, device)
    model.train()
    lr_b = 2e-4 if init == "stage1" else 5e-4
    opt = torch.optim.AdamW([{"params": model.parameters(), "lr": lr_b}, {"params": head.parameters(), "lr": 1e-3}],
                            weight_decay=1e-4)
    base = [lr_b, 1e-3]
    ti = torch.as_tensor(train_idx, device=device)
    ts = torch.as_tensor(signs, device=device, dtype=torch.float32)
    labelled = set(int(i) for i in train_idx)
    pool = np.array([i for i in range(n_met) if i not in labelled])
    hist = []
    for step in range(steps):
        f = min(1.0, (step + 1) / 20) * (0.05 + 0.95 * 0.5 * (1 + math.cos(math.pi * step / steps)))
        for gi, gr in enumerate(opt.param_groups):
            gr["lr"] = base[gi] * f
        s, _ = diff_scores(model, head, tg_h, tg_k, device)
        u = torch.as_tensor(rng.choice(pool, 4096, replace=False), device=device)
        loss = torch.nn.functional.softplus(-ts * s[ti]).mean() + 1.0 * (s[u] ** 2).mean()
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(list(model.parameters()) + list(head.parameters()), 1.0)
        opt.step()
        if step % 20 == 0 or step == steps - 1:
            hist.append(dict(step=step, loss=float(loss)))
    model.eval()
    with torch.no_grad():
        s, z = diff_scores(model, head, tg_h, tg_k, device, grad_h=False)
    return model, head, s.float().cpu().numpy(), hist


def run() -> None:
    import torch
    from pku_poc.train.common import torch_graph
    OUT.mkdir(parents=True, exist_ok=True)
    device = "cuda"
    t0 = time.time()
    g_h, g_k, R = graphs()
    n_met = g_h.n_mets
    idx = {m: i for i, m in enumerate(g_h.mets)}
    mk = [(idx[m], s_, grp, lab) for m, s_, grp, lab in MARKERS if m in idx]
    log(f"{len(mk)} marker nodes found of {len(MARKERS)}; PAH: {len(R)} reactions removed in the knocked-out graph")
    tg_h, tg_k = torch_graph(g_h, device=device), torch_graph(g_k, device=device)

    # baselines, all flux-free
    hops = met_hops(sp.csc_matrix(g_h.S), R)
    pr = ppr(sp.csc_matrix(g_h.S), R)
    sgn = side_sign(sp.csc_matrix(g_h.S), R, g_h.mets)
    model0, _ = build("stage1", device)
    model0.eval()
    with torch.no_grad():
        import torch.nn as nn
        _, z0 = diff_scores(model0, nn.Identity(), tg_h, tg_k, device, grad_h=False)
    zn0 = z0.norm(dim=-1).float().cpu().numpy() if z0.dim() == 2 else None
    del model0
    torch.cuda.empty_cache()
    np.savez(OUT / "baselines.npz", hops=hops, ppr=pr, side=sgn, untrained_norm=zn0)

    # leave molecules out: 4 folds over the molecule groups
    groups = sorted({grp for _, _, grp, _ in mk})
    rng = np.random.default_rng(0)
    rng.shuffle(groups)
    folds = [groups[k::4] for k in range(4)]
    res = {"markers": [dict(node=g_h.mets[i], sign=s_, group=grp, label=lab) for i, s_, grp, lab in mk],
           "folds": folds, "runs": {}}
    scores = {}
    for init in ("stage1", "scratch"):
        held = np.zeros(n_met, np.float32)
        out_rows = []
        for k, fold in enumerate(folds):
            tr = [(i, s_) for i, s_, grp, _ in mk if grp not in fold]
            te = [(i, s_) for i, s_, grp, _ in mk if grp in fold]
            t1 = time.time()
            model, head, s, hist = train_one(init, [i for i, _ in tr], [s_ for _, s_ in tr], tg_h, tg_k, n_met,
                                             device, seed=k)
            train_set = {i for i, _ in tr}
            pool = np.array([i for i in range(n_met) if i not in train_set])
            for i, s_ in te:
                out_rows.append(dict(node=g_h.mets[i], sign=s_, fold=k, pct=pct(np.abs(s), i, pool),
                                     sign_ok=bool(np.sign(s[i]) == s_), score=float(s[i])))
                held[i] = s[i]
            log(f"{init} fold {k} {fold}: " + ", ".join(f"{r['node']} {r['pct']:.3f}{'+' if r['sign_ok'] else '-'}"
                                                        for r in out_rows if r["fold"] == k)
                + f" ({time.time() - t1:.0f}s, final loss {hist[-1]['loss']:.3f})")
            del model, head
            torch.cuda.empty_cache()
        res["runs"][init] = out_rows
        scores[init] = held

    # baselines on the same markers and pools (pool: every metabolite that is not a marker)
    allm = {i for i, *_ in mk}
    pool = np.array([i for i in range(n_met) if i not in allm] + [])
    base_rows = []
    for i, s_, grp, lab in mk:
        pool_i = np.r_[pool, i]
        base_rows.append(dict(node=g_h.mets[i], sign=s_, hops=int(hops[i]), pct_hops=pct(-hops.astype(float), i, pool_i),
                              pct_ppr=pct(pr, i, pool_i), pct_untrained=pct(zn0, i, pool_i),
                              side=float(sgn[i]), side_ok=bool(sgn[i] == s_)))
    res["baselines"] = base_rows

    # final model on every marker: the map of scores and the explainer
    model, head, s_all, _ = train_one("stage1", [i for i, *_ in mk], [s_ for _, s_, *_ in mk], tg_h, tg_k, n_met,
                                      device, seed=9)
    sal = {}
    n_r = g_h.n_rxns
    targets = {"all": [(i, s_) for i, s_, *_ in mk]}
    for i, s_, grp, lab in mk:
        if g_h.mets[i] in ("phe_L[bc]", "tyr_L[bc]", "phlac[u]", "Brain_dopa[c]", "Brain_srtn[c]", "Skin_melanin[c]"):
            targets[g_h.mets[i]] = [(i, s_)]
    for name, tl in targets.items():
        mask = torch.ones(n_r, 1, 1, device=device, requires_grad=True)

        def patch(li, hr, hm, mask=mask):
            return (hr * mask, hm) if li == 0 else (hr, hm)
        s, _ = diff_scores(model, head, tg_h, tg_k, device, patch_k=patch, grad_h=False)
        T = sum(float(sg) * s[i] for i, sg in tl)
        model.zero_grad(set_to_none=True)
        T.backward()
        sal[name] = mask.grad.abs()[:, 0, 0].float().cpu().numpy()
    np.savez(OUT / "final.npz", score=s_all, held_stage1=scores["stage1"], held_scratch=scores["scratch"],
             marker_idx=np.array([i for i, *_ in mk]), marker_sign=np.array([s_ for _, s_, *_ in mk]),
             pah_rxns=R, **{f"sal_{k}": v for k, v in sal.items()})
    from scipy.stats import spearmanr
    rh = met_hops(sp.csc_matrix(g_h.S), R)
    Bc = sp.csc_matrix(g_h.S)
    rx_hop = np.asarray([rh[Bc.indices[Bc.indptr[j]:Bc.indptr[j + 1]]].min() if Bc.indptr[j + 1] > Bc.indptr[j]
                         else 10 ** 6 for j in range(n_r)])
    ok = rx_hop < 10 ** 6
    res["explainer_vs_hops_spearman"] = float(spearmanr(sal["all"][ok], -rx_hop[ok]).statistic)
    res["seconds"] = time.time() - t0
    (OUT / "results.json").write_text(json.dumps(res, indent=1, default=float))
    log(f"done in {(time.time() - t0) / 60:.1f} min")
    report()


def rebaseline() -> None:
    """Recompute the sign baseline (no GPU) and rewrite results.json and NOTE.md."""
    g_h, _, R = graphs()
    sgn = side_sign(sp.csc_matrix(g_h.S), R, g_h.mets)
    res = json.loads((OUT / "results.json").read_text())
    idx = {m: i for i, m in enumerate(g_h.mets)}
    for b in res["baselines"]:
        b["side"] = float(sgn[idx[b["node"]]])
        b["side_ok"] = bool(sgn[idx[b["node"]]] == b["sign"])
    (OUT / "results.json").write_text(json.dumps(res, indent=1, default=float))
    z = dict(np.load(OUT / "baselines.npz"))
    z["side"] = sgn
    np.savez(OUT / "baselines.npz", **z)
    report()


def report() -> None:
    res = json.loads((OUT / "results.json").read_text())
    B = {b["node"]: b for b in res["baselines"]}
    L = ["# Flux-free test: known PKU signals from the graph alone\n",
         f"Folds (molecules held out together): {res['folds']}. Percentile = rank of the held-out marker's |score| among "
         "all 60,436 metabolites (1.0 = first). Sign = predicted direction right.\n",
         "| Marker | Direction | GNN, stage-1 init | sign | GNN, scratch | sign | untrained difference | hops | hop rank | "
         "PageRank | side rule |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    r1 = {r["node"]: r for r in res["runs"]["stage1"]}
    r0 = {r["node"]: r for r in res["runs"]["scratch"]}
    for m in res["markers"]:
        n = m["node"]
        b = B[n]
        L.append(f"| {m['label']} | {'up' if m['sign'] > 0 else 'down'} | {r1[n]['pct']:.3f} | {'yes' if r1[n]['sign_ok'] else 'no'} | "
                 f"{r0[n]['pct']:.3f} | {'yes' if r0[n]['sign_ok'] else 'no'} | {b['pct_untrained']:.3f} | {b['hops']} | "
                 f"{b['pct_hops']:.3f} | {b['pct_ppr']:.3f} | {'yes' if b['side_ok'] else 'no'} |")

    def med(xs):
        return float(np.median(xs))
    L += ["", "| Method | Median percentile | Sign right |", "|---|---|---|",
          f"| GNN, stage-1 init (flux-free) | {med([r['pct'] for r in r1.values()]):.3f} | "
          f"{sum(r['sign_ok'] for r in r1.values())} of {len(r1)} |",
          f"| GNN, from scratch | {med([r['pct'] for r in r0.values()]):.3f} | {sum(r['sign_ok'] for r in r0.values())} of {len(r0)} |",
          f"| Untrained structural difference | {med([b['pct_untrained'] for b in B.values()]):.3f} | – |",
          f"| Hop distance from PAH | {med([b['pct_hops'] for b in B.values()]):.3f} | – |",
          f"| Personalised PageRank from PAH | {med([b['pct_ppr'] for b in B.values()]):.3f} | – |",
          f"| Substrate-side rule (PageRank from Phe minus from Tyr) | – | {sum(b['side_ok'] for b in B.values())} of {len(B)} |",
          "", f"Explainer (gradient × input on every reaction, final model) against hop distance: Spearman "
          f"{res['explainer_vs_hops_spearman']:.2f}.", f"Run time {res['seconds'] / 60:.1f} min."]
    (OUT / "NOTE.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    {"run": run, "report": report, "rebaseline": rebaseline}[sys.argv[1]]()
