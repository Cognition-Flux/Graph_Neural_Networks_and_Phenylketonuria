"""Mid-training ("LP physics"): supervised on cheap solver labels of random closures and forcings (L2).

Each perturbation is encoded exactly like a defect arm (closed set -> arm 1, forced set -> arm 0 with its level) and
labelled on 24 random markers plus growth. Zero-shot readout: residual skill on the defect validation set before
any fine-tuning (bias rows mapped from the mid-training outputs to the atlas markers).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
import torch
import torch.nn as nn

from ..data import Atlas, Perturbations
from .common import conditions, predict_atlas, val_metrics


def reset_bias(model: nn.Module, n_out: int, device: str) -> None:
    model.bias = nn.Parameter(torch.zeros(n_out, 2, device=device))


class BiasRows:
    """Temporarily replace the output bias by selected rows (zero-shot prediction on another output set)."""

    def __init__(self, model: nn.Module, rows: np.ndarray):
        self.model, self.rows = model, rows

    def __enter__(self):
        self.orig = self.model.bias
        self.model.bias = nn.Parameter(self.orig.detach()[torch.as_tensor(self.rows, device=self.orig.device)].clone())
        return self.model

    def __exit__(self, *exc):
        self.model.bias = self.orig


def perturbation_specs(p: Perturbations, idx, min_frac: float = 0.75) -> list[dict]:
    out = []
    for i in idx:
        if p.kind[i] == "forced":
            out.append({"rxns": p.rxns[i], "arm": 0, "level": math.log1p(min_frac * p.z[i]) / 12, "s": p.s[i]})
        else:
            out.append({"rxns": p.rxns[i], "arm": 1, "level": 0.0, "s": 1.0})
    return out


def midtrain(model: nn.Module, graph: dict, pert: Perturbations, atlas: Atlas, minutes: float, device: str, seed: int,
             out_dir: Path, lr: float = 1e-3, batch: int = 16, log=print, eval_every: int = 150) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    usable = np.flatnonzero(~pert.infeasible & np.isfinite(pert.y).any(axis=1))
    val = rng.choice(usable, size=max(50, len(usable) // 20), replace=False)
    train = np.setdiff1d(usable, val)
    out_idx = torch.as_tensor(pert.markers, device=device)
    reset_bias(model, len(pert.markers), device)
    kinds = np.array([0 if k == "forced" else 1 for k in pert.kind])
    ybar = np.stack([np.nanmean(np.where(kinds[train, None] == a, pert.y[train], np.nan), 0) for a in (0, 1)], 1)
    model.init_bias(torch.as_tensor(np.nan_to_num(ybar, nan=1.0), device=device, dtype=torch.float32))
    model.to(device).train()
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-4)
    pos = {int(j): a for a, j in enumerate(pert.markers)}
    atlas_rows = np.array([pos[int(j)] for j in atlas.markers])
    t0, step, hist = time.time(), 0, []
    while time.time() - t0 < minutes * 60:
        idx = rng.choice(train, size=batch, replace=False)
        cond = conditions(perturbation_specs(pert, idx), graph["n_rxn"], device)
        Y = torch.as_tensor(pert.y[idx].T, device=device, dtype=torch.float32)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            yhat = model(graph, cond, out_idx).float()
        mask = torch.isfinite(Y)
        loss = ((yhat - torch.nan_to_num(Y)) ** 2 * mask).sum() / mask.sum().clamp(min=1)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        step += 1
        if step % eval_every == 0:
            model.eval()
            with torch.no_grad():
                errs = []
                for k in range(0, len(val), batch):
                    vi = val[k:k + batch]
                    c2 = conditions(perturbation_specs(pert, vi), graph["n_rxn"], device)
                    with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                        yv = model(graph, c2, out_idx).float().cpu().numpy()
                    errs.append((yv - pert.y[vi].T) ** 2)
                vmse = float(np.nanmean(np.concatenate(errs, 1)))
            with BiasRows(model, atlas_rows):
                hh, dd = predict_atlas(model, graph, atlas.defects, atlas.sets["val"], torch.as_tensor(atlas.markers, device=device), device)
            zs = val_metrics(atlas.h[atlas.sets["val"]], atlas.d[atlas.sets["val"]], hh, dd, atlas.c)
            model.train()
            rec = {"step": step, "seconds": time.time() - t0, "loss": float(loss), "val_mse": vmse,
                   "zero_shot_skill": zs["residual_skill"], "zero_shot_ap": zs["response_ap"]}
            hist.append(rec)
            log(f"midtrain step {step} ({rec['seconds']/60:.1f} min) loss {float(loss):.4f} val mse {vmse:.5f} "
                f"zero-shot atlas skill {zs['residual_skill']:.4f} ap {zs['response_ap']:.4f}")
    torch.save({"model": model.state_dict(), "outputs": pert.markers.tolist(), "step": step}, out_dir / "midtrained.pt")
    (out_dir / "history.json").write_text(json.dumps(hist))
    return {"steps": step, "seconds": time.time() - t0, "history": hist}
