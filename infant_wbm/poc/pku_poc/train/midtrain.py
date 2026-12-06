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
             out_dir: Path, lr: float = 5e-4, batch: int = 16, log=print, eval_every: int = 150, warmup: int = 100,
             floor: float = 0.1, collapse_factor: float = 2.0) -> dict[str, Any]:
    """Time-budgeted mid-training. Learning rate: linear warm-up, then cosine decay over the time budget to floor·lr.
    Keeps the checkpoint with the lowest perturbation validation MSE. Collapse guard: if the validation MSE exceeds
    collapse_factor x the best so far, the best state is restored and training continues with half the learning
    rate and fresh optimiser moments (a 1e-3 constant-rate run collapsed to constant outputs at ~12 min)."""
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
    best_v, best_state, best_step, scale, rollbacks = np.inf, None, 0, 1.0, 0

    def set_lr() -> float:
        frac = min(1.0, (time.time() - t0) / (minutes * 60))
        f = min(1.0, (step + 1) / warmup) * (floor + (1 - floor) * 0.5 * (1 + math.cos(math.pi * frac)))
        for gr in opt.param_groups:
            gr["lr"] = lr * scale * f
        return lr * scale * f

    while time.time() - t0 < minutes * 60:
        cur_lr = set_lr()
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
            event = ""
            if np.isfinite(vmse) and vmse < best_v:
                best_v, best_step = vmse, step
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            elif best_state is not None and (not np.isfinite(vmse) or vmse > collapse_factor * best_v):
                model.load_state_dict(best_state)                      # collapse guard: back to the best state
                scale *= 0.5
                rollbacks += 1
                opt = torch.optim.AdamW(model.parameters(), lr=lr * scale, weight_decay=1e-4)
                event = f" -> collapse guard: restored step {best_step}, lr scale {scale:g}"
            rec = {"step": step, "seconds": time.time() - t0, "loss": float(loss), "val_mse": vmse,
                   "zero_shot_skill": zs["residual_skill"], "zero_shot_ap": zs["response_ap"], "lr": cur_lr,
                   "best_step": best_step, "rollbacks": rollbacks}
            hist.append(rec)
            log(f"midtrain step {step} ({rec['seconds']/60:.1f} min) lr {cur_lr:.2e} loss {float(loss):.4f} val mse {vmse:.5f} "
                f"zero-shot atlas skill {zs['residual_skill']:.4f} ap {zs['response_ap']:.4f}{event}")
    final = best_state if best_state is not None else {k: v.detach().cpu() for k, v in model.state_dict().items()}
    torch.save({"model": final, "outputs": pert.markers.tolist(), "step": best_step, "steps_run": step,
                "best_val_mse": best_v, "rollbacks": rollbacks}, out_dir / "midtrained.pt")
    (out_dir / "history.json").write_text(json.dumps(hist))
    log(f"midtrain: kept step {best_step} (val mse {best_v:.5f}) of {step}; {rollbacks} rollback(s)")
    return {"steps": step, "seconds": time.time() - t0, "history": hist, "best_step": best_step, "rollbacks": rollbacks}
