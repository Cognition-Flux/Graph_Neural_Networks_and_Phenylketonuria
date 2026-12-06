"""Training core: graph tensors, condition encoding, losses, prediction and the fit loop (fine-tuning).

A defect contributes two conditions per batch: its healthy arm (R forced to 0.75 z, arm 0) and its defect arm
(R closed, arm 1). The loss is MSE on both normalised arms plus lambda * MSE on the gene-specific residual E,
computed from the predicted shift with the training generic profile c.
"""

from __future__ import annotations

import copy
import math
import time
from typing import Any, Callable, Sequence

import numpy as np
import torch
import torch.nn as nn

from .. import metrics as M
from ..graph import GraphData, incidence
from ..models.stoichnet import Cond


def to_sparse(A, device: str, fmt: str = "csr") -> torch.Tensor:
    A = A.tocsr()
    if fmt == "csr":
        return torch.sparse_csr_tensor(torch.as_tensor(A.indptr, dtype=torch.int64),
                                       torch.as_tensor(A.indices, dtype=torch.int64),
                                       torch.as_tensor(A.data, dtype=torch.float32), size=A.shape).to(device)
    C = A.tocoo()
    idx = torch.as_tensor(np.vstack([C.row, C.col]), dtype=torch.int64)
    return torch.sparse_coo_tensor(idx, torch.as_tensor(C.data, dtype=torch.float32), size=A.shape).coalesce().to(device)


def torch_graph(g: GraphData, variant: str = "log1p", norm: str = "sym", device: str = "cuda", seed: int = 0,
                fmt: str = "csr", xr: np.ndarray | None = None, xm: np.ndarray | None = None) -> dict[str, Any]:
    mats = incidence(g.S, variant, norm, seed)
    C = g.S.tocoo()
    first_met = np.zeros(g.n_rxns, np.int64)
    first_met[C.col[::-1]] = C.row[::-1]
    return {"Xr": torch.as_tensor(g.Xr if xr is None else xr, device=device),
            "Xm": torch.as_tensor(g.Xm if xm is None else xm, device=device),
            "ops": {k: to_sparse(A, device, fmt) for k, A in mats.items()},
            "S_coo": {"row": torch.as_tensor(C.row, dtype=torch.int64, device=device),
                      "col": torch.as_tensor(C.col, dtype=torch.int64, device=device),
                      "val": torch.as_tensor(C.data, dtype=torch.float32, device=device)},
            "n_rxn": g.n_rxns, "n_met": g.n_mets, "out_met": torch.as_tensor(first_met, device=device),
            "kind": g.kind, "variant": variant}


EXTRA_FN: Callable[[dict], np.ndarray] | None = None     # optional: spec -> (n_rxn, k) per-condition features


def conditions(specs: Sequence[dict], n: int, device: str) -> Cond:
    """specs: dicts with rxns, arm (0 forced / 1 closed), level (log1p(rhs)/12), s, extra_closed (optional)."""
    B = len(specs)
    gate = torch.ones(n, B, device=device)
    in_r = torch.zeros(n, B, device=device)
    for b, sp in enumerate(specs):
        R = list(sp.get("rxns", []))
        if R:
            in_r[R, b] = 1.0
            if sp["arm"] == 1:
                gate[R, b] = 0.0
        ex = list(sp.get("extra_closed", []))
        if ex:
            gate[ex, b] = 0.0
    arm = torch.as_tensor([sp["arm"] for sp in specs], device=device, dtype=torch.long)
    extra = None
    if EXTRA_FN is not None:
        extra = torch.as_tensor(np.stack([EXTRA_FN(sp) for sp in specs], 1), device=device, dtype=torch.float32)
    return Cond(gate=gate, in_r=in_r, forced=(arm == 0).float(),
                level=torch.as_tensor([sp.get("level", 0.0) for sp in specs], device=device, dtype=torch.float32),
                orient=torch.as_tensor([sp.get("s", 1.0) for sp in specs], device=device, dtype=torch.float32), arm=arm,
                extra=extra)


def defect_specs(defects: Sequence[dict], idx: Sequence[int], min_frac: float = 0.75) -> list[dict]:
    out = []
    for i in idx:
        d = defects[i]
        lvl = math.log1p(min_frac * d["z"]) / 12
        out.append({"rxns": d["rxns"], "arm": 0, "level": lvl, "s": d["s"]})
        out.append({"rxns": d["rxns"], "arm": 1, "level": 0.0, "s": d["s"]})
    return out


def atlas_targets(h: np.ndarray, d: np.ndarray, idx: Sequence[int]) -> np.ndarray:
    """(K, 2b): columns [h_i0, d_i0, h_i1, d_i1, ...]."""
    Y = np.empty((h.shape[1], 2 * len(idx)), np.float32)
    Y[:, 0::2] = h[list(idx)].T
    Y[:, 1::2] = d[list(idx)].T
    return Y


def residual(s: torch.Tensor, c: torch.Tensor) -> torch.Tensor:
    """s: (K, b) shifts; c: (K,) generic profile -> E (K, b)."""
    alpha = (torch.nan_to_num(s) * c[:, None]).sum(0) / (c @ c)
    return s - c[:, None] * alpha[None]


def atlas_loss(yhat: torch.Tensor, Y: torch.Tensor, c: torch.Tensor, lam: float) -> torch.Tensor:
    mask = torch.isfinite(Y)
    Y0 = torch.nan_to_num(Y)
    arms = ((yhat - Y0) ** 2 * mask).sum() / mask.sum().clamp(min=1)
    s_hat = yhat[:, 1::2] - yhat[:, 0::2]
    s = Y0[:, 1::2] - Y0[:, 0::2]
    ms = mask[:, 1::2] & mask[:, 0::2]
    E_hat, E = residual(s_hat, c), residual(s, c)
    res = ((E_hat - E) ** 2 * ms).sum() / ms.sum().clamp(min=1)
    return arms + lam * res


@torch.no_grad()
def predict_atlas(model: nn.Module, graph: dict, defects: Sequence[dict], idx: Sequence[int], out_idx: torch.Tensor,
                  device: str, batch: int = 8, extra_closed: dict[int, list[int]] | None = None,
                  min_frac: float = 0.75) -> tuple[np.ndarray, np.ndarray]:
    model.eval()
    H, D = [], []
    idx = list(idx)
    for k in range(0, len(idx), batch):
        part = idx[k:k + batch]
        specs = defect_specs(defects, part, min_frac)
        if extra_closed:
            for q, i in enumerate(part):
                for sp in specs[2 * q:2 * q + 2]:
                    sp["extra_closed"] = extra_closed.get(i, [])
        cond = conditions(specs, graph["n_rxn"], device)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16, enabled=device.startswith("cuda")):
            y = model(graph, cond, out_idx).float()
        H.append(y[:, 0::2].T.cpu().numpy())
        D.append(y[:, 1::2].T.cpu().numpy())
    model.train()
    return np.clip(np.concatenate(H), -1, 1), np.clip(np.concatenate(D), -1, 1)


def val_metrics(h: np.ndarray, d: np.ndarray, hh: np.ndarray, dd: np.ndarray, c: np.ndarray) -> dict[str, float]:
    s, sh = d - h, dd - hh
    cc = float(c @ c)
    E = s - np.outer(np.nan_to_num(s) @ c / cc, c)
    Eh = sh - np.outer(sh @ c / cc, c)
    mse = float(np.nanmean((np.r_[hh, dd] - np.r_[h, d]) ** 2))
    return {"residual_skill": M.residual_skill(E, Eh), "response_ap": M.response_ap(E, Eh), "mse": mse}


def lr_lambda(warmup: int, total: int, floor: float = 1e-2) -> Callable[[int], float]:
    def f(step: int) -> float:
        if step < warmup:
            return (step + 1) / warmup
        p = (step - warmup) / max(1, total - warmup)
        return floor + (1 - floor) * 0.5 * (1 + math.cos(math.pi * min(p, 1.0)))
    return f


def fit(model: nn.Module, graph: dict, atlas, train_idx: Sequence[int], val_idx: Sequence[int], steps: int,
        hp: dict[str, Any], device: str, seed: int, log: Callable[[str], None] | None = None,
        init_bias: bool = True, params: Sequence[nn.Parameter] | None = None,
        extra_batches: Callable[[int], tuple[torch.Tensor, dict]] | None = None,
        penalty: Callable[[nn.Module, int], torch.Tensor] | None = None,
        trial=None, report_every: int = 0, time_limit: float | None = None, min_frac: float = 0.75,
        collapse_factor: float = 2.0) -> dict[str, Any]:
    """Fine-tuning loop on the atlas. Returns history, best (validation residual skill) state and timing.
    Collapse guard: if the validation MSE exceeds collapse_factor x its best so far (or is not finite), the best state is
    restored, the learning rate halved and the optimiser moments reset (a constant 1e-3 run of this network once
    collapsed to constant outputs)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    model.to(device).train()
    out_idx = torch.as_tensor(atlas.markers, device=device)
    c = torch.as_tensor(np.nan_to_num(atlas.c), device=device, dtype=torch.float32)
    if init_bias:
        tr = list(train_idx)
        ybar = np.stack([np.nanmean(atlas.h[tr], 0), np.nanmean(atlas.d[tr], 0)], 1)
        model.init_bias(torch.as_tensor(np.nan_to_num(ybar, nan=1.0), device=device, dtype=torch.float32))
    if params is not None and len(params) and isinstance(params[0], dict):      # parameter groups (layer-wise lr)
        groups = [{"params": [p for p in g["params"] if p.requires_grad], "lr": g["lr"]} for g in params]
        groups = [g for g in groups if g["params"]]
        params = [p for g in groups for p in g["params"]]
        opt = torch.optim.AdamW(groups, lr=hp.get("lr", 1e-3), weight_decay=hp.get("weight_decay", 1e-4))
    else:
        params = [p for p in (params if params is not None else model.parameters()) if p.requires_grad]
        opt = torch.optim.AdamW(params, lr=hp.get("lr", 1e-3), weight_decay=hp.get("weight_decay", 1e-4))
    sched = torch.optim.lr_scheduler.LambdaLR(opt, lr_lambda(hp.get("warmup", 100), steps))
    bd, lam = hp.get("batch_defects", 8), hp.get("lambda_E", 1.0)
    train_idx = np.asarray(list(train_idx))
    every = hp.get("eval_every", 200)
    hist, best, best_state = [], -np.inf, None
    best_mse, best_step, rollbacks = np.inf, 0, 0
    t0 = time.time()
    order = rng.permutation(train_idx)
    ptr = 0
    for step in range(1, steps + 1):
        if ptr + bd > len(order):
            order, ptr = rng.permutation(train_idx), 0
        idx = order[ptr:ptr + bd]
        ptr += bd
        cond = conditions(defect_specs(atlas.defects, idx, min_frac), graph["n_rxn"], device)
        Y = torch.as_tensor(atlas_targets(atlas.h, atlas.d, idx), device=device)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16, enabled=device.startswith("cuda")):
            yhat = model(graph, cond, out_idx).float()
        loss = atlas_loss(yhat, Y, c, lam)
        if extra_batches is not None:
            loss = loss + extra_batches(step)
        if penalty is not None:
            loss = loss + penalty(model, step)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(params, hp.get("grad_clip", 1.0))
        opt.step()
        sched.step()
        late = step > 0.7 * steps
        if step % every == 0 or (late and step % max(1, every // 2) == 0) or step == steps:
            hh, dd = predict_atlas(model, graph, atlas.defects, val_idx, out_idx, device, min_frac=min_frac)
            vm = val_metrics(atlas.h[list(val_idx)], atlas.d[list(val_idx)], hh, dd, atlas.c)
            vm.update(step=step, loss=float(loss), seconds=time.time() - t0)
            hist.append(vm)
            if log:
                log(f"step {step}/{steps} loss {float(loss):.4f} val skill {vm['residual_skill']:.4f} "
                    f"ap {vm['response_ap']:.4f} mse {vm['mse']:.5f} ({vm['seconds']:.0f}s)")
            if best_state is not None and np.isfinite(best_mse) and (not np.isfinite(vm["mse"]) or vm["mse"] > collapse_factor * best_mse):
                model.load_state_dict(best_state)                       # collapse guard
                opt.state.clear()
                sched.base_lrs = [b_ * 0.5 for b_ in sched.base_lrs]
                rollbacks += 1
                vm["rollback"] = True
                if log:
                    log(f"collapse guard at step {step}: validation MSE {vm['mse']:.5f} > {collapse_factor:g} x best "
                        f"{best_mse:.5f}; restored step {best_step}, learning rate halved")
            else:
                best_mse = min(best_mse, vm["mse"]) if np.isfinite(vm["mse"]) else best_mse
                if np.isfinite(vm["residual_skill"]) and vm["residual_skill"] > best:
                    best, best_step = vm["residual_skill"], step
                    best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            if trial is not None:
                trial.report(vm["residual_skill"], step)
                if trial.should_prune():
                    import optuna
                    raise optuna.TrialPruned()
        if time_limit and time.time() - t0 > time_limit:
            if log:
                log(f"time limit reached at step {step}")
            break
    if best_state is None:
        best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
    return {"history": hist, "best_val": best, "best_state": best_state, "steps": step,
            "seconds": time.time() - t0, "opt_state": opt.state_dict(), "rollbacks": rollbacks, "best_step": best_step}


def inconclusive(hist: list[dict], drop: float = 0.05) -> bool:
    """Validation MSE at the end more than `drop` below its value at 80 % of training."""
    if len(hist) < 3:
        return False
    last = hist[-1]
    target = 0.8 * last["step"]
    ref = min(hist, key=lambda h: abs(h["step"] - target))
    return bool(last["mse"] < (1 - drop) * ref["mse"])


def count_params(model: nn.Module) -> int:
    return sum(p.numel() for p in model.parameters())
