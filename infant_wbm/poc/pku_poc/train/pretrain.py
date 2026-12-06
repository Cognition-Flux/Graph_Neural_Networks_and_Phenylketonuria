"""Self-supervised pre-training of the backbone on unlabelled networks (single cell, Human-GEM, infant whole body).

Objectives on the unperturbed graph (one condition):
  masked metabolite chemistry   15 % of metabolites lose compartment, charge, element counts and mass; predict them
  masked reaction attributes    15 % of reactions lose bounds class, reversibility, transport and EC class; predict
                                reversibility, transport and EC class
  incidence completion          15 % of incidences are removed from the message operators; for each, predict
                                presence (against a 2-hop non-incident metabolite), role (substrate / product) and
                                log1p|coefficient|
Readouts on fixed held-out masks: compartment accuracy, element R^2, reversibility AUROC, incidence AUROC, role accuracy.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F

from ..graph import GraphData, incidence
from ..models.stoichnet import mlp
from .common import conditions, to_sparse

MET_COMP = slice(0, 11)       # 9 compartments + other + biofluid flag
MET_CHARGE, MET_CHARGE_MISS = 11, 12
MET_EL = slice(13, 19)
MET_HASF, MET_MASS = 19, 20
RXN_BOUNDS = slice(0, 7)      # bound classes + reversible
RXN_REV, RXN_TRANS = 6, 11
RXN_EC = slice(12, 20)


class Heads(nn.Module):
    def __init__(self, d: int):
        super().__init__()
        self.met = mlp(d, 10 + 6 + 1, hidden=d)
        self.rxn = mlp(d, 2 + 8, hidden=d)
        self.inc = mlp(2 * d, 3, hidden=d)


class Masks:
    """K pre-drawn incidence masks per graph (operators rebuilt once), plus attribute masks drawn per step."""

    def __init__(self, g: GraphData, device: str, k: int, frac: float, seed: int, variant: str = "log1p"):
        rng = np.random.default_rng(seed)
        C = g.S.tocoo()
        self.g, self.device, self.frac = g, device, frac
        # hard negatives: a random metabolite of the same compartment as the true partner (collisions are rare)
        comp = np.array(g.met_comp)
        groups = {c: np.flatnonzero(comp == c) for c in np.unique(comp)}
        self.variants = []
        for _ in range(k):
            drop = rng.random(C.nnz) < frac
            keep = ~drop
            S_keep = sp.csc_matrix((C.data[keep], (C.row[keep], C.col[keep])), shape=C.shape)
            ops = {name: to_sparse(M, device) for name, M in incidence(S_keep, variant).items()}
            r, i, v = C.col[drop], C.row[drop], C.data[drop]
            neg = np.empty_like(i)
            for c, members in groups.items():
                sel = comp[i] == c
                neg[sel] = members[rng.integers(0, len(members), int(sel.sum()))]
            t = lambda x: torch.as_tensor(x, device=device)
            self.variants.append({"ops": ops, "r": t(r), "i": t(i), "neg": t(neg), "role": t((v > 0).astype(np.float32)),
                                  "coef": t(np.log1p(np.abs(v)).astype(np.float32))})


def _attr_mask(g: GraphData, rng: np.random.Generator, frac: float):
    mm = rng.random(g.n_mets) < frac
    rm = rng.random(g.n_rxns) < frac
    Xm = g.Xm.copy()
    Xm[mm, :MET_MASS + 1] = 0
    Xr = g.Xr.copy()
    Xr[rm, RXN_BOUNDS] = 0
    Xr[rm, RXN_TRANS] = 0
    Xr[rm, RXN_EC] = 0
    return Xr, Xm, np.flatnonzero(mm), np.flatnonzero(rm)


def _losses(model, heads, gt: dict, g: GraphData, Xr, Xm, mm, rm, var, device) -> tuple[torch.Tensor, dict]:
    graph = {**gt, "Xr": torch.as_tensor(Xr, device=device), "Xm": torch.as_tensor(Xm, device=device), "ops": var["ops"]}
    cond = conditions([{"rxns": [], "arm": 1}], g.n_rxns, device)
    with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        _, hidden, hm = model(graph, cond, torch.zeros(1, dtype=torch.long, device=device), return_hidden=True)
    hr, hm = hidden[-1][:, 0].float(), hm[:, 0].float()
    out = {}
    mmt = torch.as_tensor(mm, device=device)
    rmt = torch.as_tensor(rm, device=device)
    pm = heads.met(hm[mmt])
    comp_t = torch.as_tensor(np.argmax(g.Xm[mm][:, :10], 1), device=device)
    el_t = torch.as_tensor(g.Xm[mm][:, MET_EL], device=device)
    has_f = torch.as_tensor(g.Xm[mm][:, MET_HASF], device=device)
    ch_t = torch.as_tensor(g.Xm[mm][:, MET_CHARGE], device=device)
    ch_ok = torch.as_tensor(1 - g.Xm[mm][:, MET_CHARGE_MISS], device=device)
    out["comp"] = F.cross_entropy(pm[:, :10], comp_t)
    out["elements"] = (((pm[:, 10:16] - el_t) ** 2).mean(1) * has_f).sum() / has_f.sum().clamp(min=1)
    out["charge"] = (((pm[:, 16] - ch_t) ** 2) * ch_ok).sum() / ch_ok.sum().clamp(min=1)
    pr = heads.rxn(hr[rmt])
    rev_t = torch.as_tensor(g.Xr[rm][:, RXN_REV], device=device)
    tr_t = torch.as_tensor(g.Xr[rm][:, RXN_TRANS], device=device)
    ec_t = torch.as_tensor(np.argmax(g.Xr[rm][:, RXN_EC], 1), device=device)
    out["reversible"] = F.binary_cross_entropy_with_logits(pr[:, 0], rev_t)
    out["transport"] = F.binary_cross_entropy_with_logits(pr[:, 1], tr_t)
    out["ec"] = F.cross_entropy(pr[:, 2:], ec_t)
    pos = heads.inc(torch.cat([hr[var["r"]], hm[var["i"]]], -1))
    neg = heads.inc(torch.cat([hr[var["r"]], hm[var["neg"]]], -1))
    out["incidence"] = F.binary_cross_entropy_with_logits(torch.cat([pos[:, 0], neg[:, 0]]),
                                                          torch.cat([torch.ones_like(pos[:, 0]), torch.zeros_like(neg[:, 0])]))
    out["role"] = F.binary_cross_entropy_with_logits(pos[:, 1], var["role"])
    out["coef"] = F.mse_loss(pos[:, 2], var["coef"])
    readouts = {"comp_acc": float((pm[:, :10].argmax(1) == comp_t).float().mean()),
                "inc_auroc": _auroc(torch.cat([pos[:, 0], neg[:, 0]]).detach(),
                                    torch.cat([torch.ones_like(pos[:, 0]), torch.zeros_like(neg[:, 0])])),
                "role_acc": float(((pos[:, 1] > 0).float() == var["role"]).float().mean()),
                "rev_auroc": _auroc(pr[:, 0].detach(), rev_t)}
    return sum(out.values()), {**{k: float(v) for k, v in out.items()}, **readouts}


def _auroc(score: torch.Tensor, y: torch.Tensor) -> float:
    s, yy = score.float().cpu().numpy(), y.float().cpu().numpy()
    if yy.min() == yy.max():
        return float("nan")
    order = np.argsort(s)
    ranks = np.empty(len(s))
    ranks[order] = np.arange(1, len(s) + 1)
    npos = yy.sum()
    return float((ranks[yy == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(yy) - npos)))


def pretrain(model: nn.Module, graphs: dict[str, GraphData], gts: dict[str, dict], minutes: float, device: str,
             out_dir: Path, seed: int, frac: float = 0.15, k_masks: int = 6, lr: float = 1e-3, log=print,
             checkpoint_every_min: float = 5) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    heads = Heads(model.width).to(device)
    masks = {k: Masks(g, device, k_masks, frac, seed + i) for i, (k, g) in enumerate(graphs.items())}
    held = {k: Masks(g, device, 1, frac, seed + 100 + i) for i, (k, g) in enumerate(graphs.items())}
    params = list(model.parameters()) + list(heads.parameters())
    opt = torch.optim.AdamW(params, lr=lr, weight_decay=1e-4)
    t0, step, last_ck = time.time(), 0, time.time()
    hist = []
    names = list(graphs)
    model.to(device).train()
    while time.time() - t0 < minutes * 60:
        kind = names[step % len(names)]
        g = graphs[kind]
        Xr, Xm, mm, rm = _attr_mask(g, rng, frac)
        var = masks[kind].variants[rng.integers(len(masks[kind].variants))]
        loss, parts = _losses(model, heads, gts[kind], g, Xr, Xm, mm, rm, var, device)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(params, 1.0)
        opt.step()
        step += 1
        if step % 60 == 0:
            model.eval()
            ev = {}
            with torch.no_grad():
                for kk, gg in graphs.items():
                    r2 = np.random.default_rng(seed + 7)
                    Xr2, Xm2, mm2, rm2 = _attr_mask(gg, r2, frac)
                    _, p2 = _losses(model, heads, gts[kk], gg, Xr2, Xm2, mm2, rm2, held[kk].variants[0], device)
                    ev[kk] = p2
            model.train()
            rec = {"step": step, "seconds": time.time() - t0, "train": {kind: parts}, "heldout": ev}
            hist.append(rec)
            log(f"pretrain step {step} ({rec['seconds']/60:.1f} min): " +
                "; ".join(f"{kk} comp {v['comp_acc']:.3f} inc {v['inc_auroc']:.3f} role {v['role_acc']:.3f}" for kk, v in ev.items()))
        if time.time() - last_ck > checkpoint_every_min * 60:
            torch.save({"model": model.state_dict(), "heads": heads.state_dict(), "step": step}, out_dir / "checkpoint.pt")
            last_ck = time.time()
    torch.save({"model": model.state_dict(), "heads": heads.state_dict(), "step": step}, out_dir / "backbone.pt")
    (out_dir / "history.json").write_text(json.dumps(hist))
    return {"steps": step, "seconds": time.time() - t0, "history": hist}
