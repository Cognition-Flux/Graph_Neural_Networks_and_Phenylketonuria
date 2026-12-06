"""GPU lane of the programme: pre-training, search, mid-training, fine-tuning regimes, controls, families,
strategies, ablations, post-training, Human-GEM transfer, baselines, freeze and the locked evaluation.

Every stage writes RUN/gpu/<stage>/ and leaves RUN/gpu/<stage>.DONE. Runs save their best (validation) state,
their history and predictions for every defect (test metrics stay locked until FROZEN.json exists).
"""

from __future__ import annotations

import copy
import json
import math
import subprocess
import sys
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

import numpy as np
import torch
import torch.nn as nn

from . import evaluate as EV
from . import metrics as M
from .data import Atlas, load_atlas, load_graph, load_l6, load_perturbations
from .models.others import build_model
from .train.common import (conditions, count_params, defect_specs, fit, inconclusive, predict_atlas, torch_graph,
                           val_metrics)

DEVICE = "cuda"


@dataclass
class Ctx:
    run: Path
    cfg: dict[str, Any]
    steps: int
    log_path: Path
    graphs: dict = field(default_factory=dict)
    tgraphs: dict = field(default_factory=dict)
    atlases: dict = field(default_factory=dict)

    def log(self, msg: str) -> None:
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(self.log_path, "a") as fh:
            fh.write(line + "\n")

    def g(self, kind: str = "redhuman"):
        if kind not in self.graphs:
            self.graphs[kind] = load_graph(str(self.run), kind)
        return self.graphs[kind]

    def tg(self, kind: str = "redhuman", variant: str = "log1p", norm: str = "sym", seed: int = 0, xr=None, tag: str = ""):
        key = (kind, variant, norm, seed, tag)
        if key not in self.tgraphs:
            self.tgraphs[key] = torch_graph(self.g(kind), variant, norm, DEVICE, seed, xr=xr)
        return self.tgraphs[key]

    def atlas(self, regime: str = "strict", kind: str = "redhuman") -> Atlas:
        key = (kind, regime)
        if key not in self.atlases:
            self.atlases[key] = load_atlas(self.run, kind, regime)
        return self.atlases[key]

    def split_named(self, name: str) -> int:
        return int(json.loads((self.run / "splits.json").read_text())["redhuman"]["named"][name])

    def stage_dir(self, stage: str) -> Path:
        p = self.run / "gpu" / stage
        p.mkdir(parents=True, exist_ok=True)
        return p

    def done(self, stage: str) -> bool:
        return (self.run / "gpu" / f"{stage}.DONE").exists()

    def finish(self, stage: str, info: dict) -> None:
        (self.run / "gpu" / f"{stage}.DONE").write_text(json.dumps(info, default=str))


def backbone_hp(cfg) -> dict:
    b = cfg["model"]["backbone"]
    return {"width": b["width"], "layers": b["layers"], "global_node": b["global_node"], "gene_node": b["gene_node"]}


def train_hp(cfg, **over) -> dict:
    m = cfg["model"]
    hp = {"lr": m["lr"], "weight_decay": m["weight_decay"], "warmup": m["warmup_steps"], "grad_clip": m["grad_clip"],
          "lambda_E": m["loss_lambda_E"], "batch_defects": m["batch_defects"], "eval_every": 100}
    hp.update(over)
    return hp


def make_model(ctx: Ctx, family: str, hp: dict, n_out: int | None = None, f_r: int | None = None) -> nn.Module:
    g = ctx.g()
    return build_model(family, f_r or g.Xr.shape[1], g.Xm.shape[1], n_out or len(g.markers), **hp).to(DEVICE)


def load_backbone(model: nn.Module, path: Path) -> None:
    sd = torch.load(path, map_location=DEVICE)
    sd = sd.get("model", sd)
    own = model.state_dict()
    keep = {k: v for k, v in sd.items() if k in own and own[k].shape == v.shape and not k.startswith("bias")}
    model.load_state_dict(keep, strict=False)


def finetune(ctx: Ctx, stage: str, name: str, family: str, hp_model: dict, hp_train: dict, seed: int,
             atlas: Atlas | None = None, graph: dict | None = None, init: Path | None = None, steps: int | None = None,
             time_limit: float | None = None, params_fn: Callable | None = None, f_r: int | None = None,
             extra_batches=None, penalty=None, model: nn.Module | None = None, save: bool = True,
             init_bias: bool = True) -> dict:
    out = ctx.stage_dir(stage) / name
    if (out / "record.json").exists():
        return json.loads((out / "record.json").read_text())
    out.mkdir(parents=True, exist_ok=True)
    atlas = atlas or ctx.atlas()
    graph = graph or ctx.tg()
    torch.manual_seed(seed)
    model = model or make_model(ctx, family, hp_model, f_r=f_r)
    if init is not None:
        load_backbone(model, init)
    params = params_fn(model) if params_fn else None
    t0 = time.time()
    # default run length: ctx.steps at 8 defects per step, scaled so every run sees the same number of training samples
    n_steps = steps or max(1, round(ctx.steps * 8 / hp_train.get("batch_defects", 8)))
    res = fit(model, graph, atlas, atlas.sets["train"], atlas.sets["val"], n_steps, hp_train, DEVICE, seed,
              log=lambda s: ctx.log(f"{stage}/{name}: {s}"), params=params, extra_batches=extra_batches,
              penalty=penalty, time_limit=time_limit, init_bias=init_bias)
    model.load_state_dict(res["best_state"])
    allidx = list(range(len(atlas.defects)))
    hh, dd = predict_atlas(model, graph, atlas.defects, allidx, torch.as_tensor(atlas.markers, device=DEVICE), DEVICE)
    if save:
        torch.save({"model": res["best_state"], "family": family, "hp": hp_model}, out / "model.pt")
    np.savez(out / "pred.npz", h=hh, d=dd)
    rec = {"name": name, "stage": stage, "family": family, "hp_model": hp_model, "hp_train": hp_train, "seed": seed,
           "init": str(init) if init else None, "best_val": res["best_val"], "steps": res["steps"],
           "seconds": time.time() - t0, "params": count_params(model), "inconclusive": inconclusive(res["history"]),
           "rollbacks": res.get("rollbacks", 0), "best_step": res.get("best_step"),
           "history": res["history"], "pred": str(out / "pred.npz")}
    (out / "record.json").write_text(json.dumps(rec, default=float))
    ctx.log(f"{stage}/{name}: best val skill {res['best_val']:.4f} in {rec['seconds']/60:.1f} min ({res['steps']} steps)")
    del model
    torch.cuda.empty_cache()
    return rec


# ---------------------------------------------------------------- pre-training and mid-training

def stage_pretrain(ctx: Ctx) -> None:
    from .train.pretrain import pretrain
    pc = ctx.cfg["pretraining"]
    kinds = ["redhuman", "humangem", "wholebody"]
    graphs = {k: ctx.g(k) for k in kinds}
    gts = {k: ctx.tg(k) for k in kinds}
    model = make_model(ctx, "stoichnet", backbone_hp(ctx.cfg), n_out=1)
    ctx.log(f"pretrain: backbone {count_params(model):,} parameters; graphs " +
            ", ".join(f"{k} {g.n_mets + g.n_rxns:,} nodes / {g.S.nnz:,} incidences" for k, g in graphs.items()))
    res = pretrain(model, graphs, gts, pc["minutes"], DEVICE, ctx.stage_dir("pretrain"), ctx.cfg["seed"],
                   frac=pc["mask_frac"], log=ctx.log, checkpoint_every_min=pc["checkpoint_every_min"])
    ctx.finish("pretrain", {"steps": res["steps"], "seconds": res["seconds"]})


def stage_midtrain(ctx: Ctx, init: Path | None, name: str) -> Path:
    from .train.midtrain import midtrain
    out = ctx.stage_dir("midtrain") / name
    if (out / "midtrained.pt").exists():
        return out / "midtrained.pt"
    pert = load_perturbations(ctx.run)
    model = make_model(ctx, "stoichnet", backbone_hp(ctx.cfg), n_out=len(pert.markers))
    if init is not None:
        load_backbone(model, init)
    midtrain(model, ctx.tg(), pert, ctx.atlas(), ctx.cfg["midtraining"]["minutes"], DEVICE, ctx.cfg["seed"], out,
             log=lambda s: ctx.log(f"midtrain/{name}: {s}"))
    return out / "midtrained.pt"


# ---------------------------------------------------------------- hyper-parameter and architecture search

def sample_hp(trial, family: str) -> tuple[dict, dict]:
    hpm: dict[str, Any] = {"dropout": trial.suggest_categorical("dropout", [0.0, 0.1, 0.2])}
    if family in ("stoichnet", "transformer"):
        hpm.update(layers=trial.suggest_categorical("layers", [4, 6, 8, 12, 16, 24] if family == "stoichnet" else [4, 6, 8, 12]),
                   width=trial.suggest_categorical("width", [32, 64, 96, 128] if family == "stoichnet" else [32, 64]),
                   global_node=trial.suggest_categorical("global_node", [True, False]),
                   gene_node=trial.suggest_categorical("gene_node", [True, False]),
                   jk=trial.suggest_categorical("jk", ["none", "max", "cat"]))
        hpm["_coef"] = trial.suggest_categorical("coef", ["log1p", "raw", "sign"])
        hpm["_norm"] = trial.suggest_categorical("norm", ["sym", "mean"])
    elif family in ("gine", "gatv2", "hypergraph"):
        hpm.update(layers=trial.suggest_categorical("layers", [4, 6, 8]), width=trial.suggest_categorical("width", [32, 64]))
    else:
        hpm.update(width=trial.suggest_categorical("width", [64, 128]))
    hpt = {"lr": trial.suggest_float("lr", 5e-4, 5e-3, log=True),
           "weight_decay": trial.suggest_float("weight_decay", 1e-6, 1e-3, log=True),
           "batch_defects": trial.suggest_categorical("batch_defects", [4, 8]),
           "lambda_E": trial.suggest_categorical("lambda_E", [1.0, 3.0, 10.0])}
    return hpm, hpt


def stage_d1(ctx: Ctx) -> dict:
    import optuna
    sc = ctx.cfg["search"]["d1"]
    out = ctx.stage_dir("d1")
    storage = f"sqlite:///{out / 'optuna.db'}"
    budget = sc["max_minutes_per_trial"] * 60
    plan = ["stoichnet"] * sc["stoichnet_trials"] + ["gine", "gine", "gatv2", "hypergraph", "hypergraph", "transformer", "transformer", "deepsets"]
    for fam in sorted(set(plan)):
        n_target = plan.count(fam)
        study = optuna.create_study(study_name=f"d1_{fam}", storage=storage, load_if_exists=True, direction="maximize",
                                    sampler=optuna.samplers.TPESampler(seed=ctx.cfg["seed"]),
                                    pruner=optuna.pruners.MedianPruner(n_startup_trials=3, n_warmup_steps=200))
        done = len([t for t in study.trials if t.state in (optuna.trial.TrialState.COMPLETE, optuna.trial.TrialState.PRUNED)])

        def objective(trial, fam=fam):
            hpm, hpt = sample_hp(trial, fam)
            coef, norm = hpm.pop("_coef", "log1p"), hpm.pop("_norm", "sym")
            graph = ctx.tg(variant=coef, norm=norm)
            torch.manual_seed(ctx.cfg["seed"])
            try:
                model = make_model(ctx, fam, hpm)
                res = fit(model, graph, ctx.atlas(), ctx.atlas().sets["train"], ctx.atlas().sets["val"], 100000,
                          train_hp(ctx.cfg, **hpt), DEVICE, ctx.cfg["seed"], trial=trial, time_limit=budget,
                          log=lambda s: None)
            except torch.OutOfMemoryError:
                torch.cuda.empty_cache()
                raise optuna.TrialPruned("out of memory")
            finally:
                torch.cuda.empty_cache()
            trial.set_user_attr("steps", res["steps"])
            trial.set_user_attr("params", count_params(model))
            ctx.log(f"d1/{fam} trial {trial.number}: {trial.params} -> val skill {res['best_val']:.4f} ({res['steps']} steps)")
            return res["best_val"]

        if n_target > done:
            study.optimize(objective, n_trials=n_target - done, catch=(RuntimeError,))
    summary = {}
    for fam in sorted(set(plan)):
        st = optuna.load_study(study_name=f"d1_{fam}", storage=storage)
        comp = [t for t in st.trials if t.state == optuna.trial.TrialState.COMPLETE]
        if comp:
            b = max(comp, key=lambda t: t.value)
            summary[fam] = {"value": b.value, "params": b.params, "n_complete": len(comp), "n_total": len(st.trials)}
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    ctx.finish("d1", summary)
    return summary


def hp_from_trial(params: dict, family: str) -> tuple[dict, dict, str, str]:
    p = dict(params)
    coef, norm = p.pop("coef", "log1p"), p.pop("norm", "sym")
    hpt = {k: p.pop(k) for k in ("lr", "weight_decay", "batch_defects", "lambda_E") if k in p}
    return p, hpt, coef, norm


def stage_d2(ctx: Ctx, init: Path) -> dict:
    import optuna
    sc = ctx.cfg["search"]["d2"]
    out = ctx.stage_dir("d2")
    study = optuna.create_study(study_name="d2", storage=f"sqlite:///{out / 'optuna.db'}", load_if_exists=True,
                                direction="maximize", sampler=optuna.samplers.TPESampler(seed=ctx.cfg["seed"] + 1),
                                pruner=optuna.pruners.MedianPruner(n_startup_trials=3, n_warmup_steps=200))

    def objective(trial):
        base = d1_train_hp(ctx)
        hpt = dict(base, lr=trial.suggest_float("lr", 3e-4, 5e-3, log=True),
                   weight_decay=trial.suggest_float("weight_decay", 1e-6, 1e-3, log=True),
                   warmup=trial.suggest_categorical("warmup", [50, 100, 200]),
                   lambda_E=trial.suggest_categorical("lambda_E", [1.0, 3.0, 10.0]))
        decay = trial.suggest_categorical("layer_decay", [1.0, 0.9, 0.8])
        model = make_model(ctx, "stoichnet", backbone_hp(ctx.cfg))
        load_backbone(model, init)
        res = fit(model, ctx.tg(), ctx.atlas(), ctx.atlas().sets["train"], ctx.atlas().sets["val"], 100000, hpt, DEVICE,
                  ctx.cfg["seed"], trial=trial, time_limit=sc["max_minutes_per_trial"] * 60, log=lambda s: None,
                  params=None if decay == 1.0 else layer_decay_groups(model, hpt["lr"], decay))
        ctx.log(f"d2 trial {trial.number}: {trial.params} -> val skill {res['best_val']:.4f}")
        torch.cuda.empty_cache()
        return res["best_val"]

    done = len([t for t in study.trials if t.state in (optuna.trial.TrialState.COMPLETE, optuna.trial.TrialState.PRUNED)])
    if sc["trials"] > done:
        study.optimize(objective, n_trials=sc["trials"] - done, catch=(RuntimeError,))
    b = study.best_trial
    summary = {"value": b.value, "params": b.params}
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    ctx.finish("d2", summary)
    return summary


def layer_decay_groups(model: nn.Module, lr: float, decay: float):
    """Layer-wise learning-rate decay: parameter groups whose lr shrinks with distance from the head."""
    L = len(model.layers)
    groups = []
    for name, p in model.named_parameters():
        if name.startswith("layers."):
            k = int(name.split(".")[1])
            scale = decay ** (L - k)
        elif name.startswith(("enc_", "g0", "q0")):
            scale = decay ** (L + 1)
        else:
            scale = 1.0
        groups.append({"params": [p], "lr": lr * scale})
    return groups


# ---------------------------------------------------------------- strategies (X5)

class LoRALinear(nn.Module):
    def __init__(self, base: nn.Linear, r: int = 8):
        super().__init__()
        self.base = base
        for p in base.parameters():
            p.requires_grad = False
        self.A = nn.Parameter(torch.randn(r, base.in_features, device=base.weight.device) * 0.01)
        self.B = nn.Parameter(torch.zeros(base.out_features, r, device=base.weight.device))

    def forward(self, x):
        return self.base(x) + (x @ self.A.T) @ self.B.T


def apply_strategy(model: nn.Module, strategy: str) -> list:
    if strategy == "full":
        return [p for p in model.parameters()]
    for p in model.parameters():
        p.requires_grad = False
    keep = [model.head, model.bias]
    if strategy == "last3":
        keep += list(model.layers[-3:])
    elif strategy == "lora":
        for layer in model.layers:
            for mlp_ in (layer.ur, layer.um):
                for i, mod in enumerate(mlp_):
                    if isinstance(mod, nn.Linear):
                        mlp_[i] = LoRALinear(mod)
        params = [p for n, p in model.named_parameters() if n.endswith((".A", ".B"))]
        for p in params:
            p.requires_grad = True
        for p in list(model.head.parameters()) + [model.bias]:
            p.requires_grad = True
        return params + list(model.head.parameters()) + [model.bias]
    params = []
    for k in keep:
        ps = [k] if isinstance(k, nn.Parameter) else list(k.parameters())
        for p in ps:
            p.requires_grad = True
        params += ps
    return params


# ---------------------------------------------------------------- feature ablations (X13)

def ablation_features(ctx: Ctx, which: str) -> np.ndarray:
    g = ctx.g()
    Xr = g.Xr
    if which == "subsystem":
        top = [s for s, _ in Counter(g.rxn_subsystem).most_common(30)]
        extra = np.array([[float(s == t) for t in top] + [float(s not in top)] for s in g.rxn_subsystem], np.float32)
    elif which == "thermo":
        net = ctx.g().extra
        from pku_wbm.screen import stages as ST
        n, _, _, _ = ST.setup_network(ctx.cfg, "redhuman")
        dg = np.asarray(n.fields.get("rxnDeltaGR"), float).ravel()
        er = np.asarray(n.fields.get("rxnDeltaGRerr"), float).ravel()
        ok = np.isfinite(dg) & (np.abs(dg) < 1e6)
        extra = np.c_[np.where(ok, np.clip(dg / 100, -3, 3), 0), np.where(ok, np.clip(er / 10, 0, 3), 0), (~ok).astype(float)].astype(np.float32)
    elif which == "gpr":
        from pku_wbm.screen.protocol import compile_rule
        rows = []
        for r in g.extra["rules"]:
            c = compile_rule(r)
            if c is None:
                rows.append([0, 0, 0, 0])
                continue
            n_or = r.lower().count(" or ") + 1
            clauses = [cl for cl in r.replace("(", " ").replace(")", " ").lower().split(" or ")]
            rows.append([math.log1p(len(c[0])), math.log1p(n_or), math.log1p(max(cl.count(" and ") + 1 for cl in clauses)), 1])
        extra = np.array(rows, np.float32)
    else:
        raise ValueError(which)
    return np.c_[Xr, extra].astype(np.float32)


# ---------------------------------------------------------------- shuffled labels

def shuffled_atlas(atlas: Atlas, seed: int) -> Atlas:
    a = copy.copy(atlas)
    tr = np.array(atlas.sets["train"])
    perm = np.random.default_rng(seed).permutation(tr)
    a.h, a.d = atlas.h.copy(), atlas.d.copy()
    a.h[tr], a.d[tr] = atlas.h[perm], atlas.d[perm]
    return a


# ---------------------------------------------------------------- baselines (CPU)

def stage_baselines(ctx: Ctx) -> None:
    from .baselines import run_baselines
    out = ctx.stage_dir("baselines")
    wt = np.load(ctx.run / "wt_solutions.npz")
    res = run_baselines(ctx.g(), ctx.atlas(), ctx.cfg["seed"], wt_flux=wt["V"])
    for k, v in res.items():
        if not k.startswith("_"):
            np.savez(out / f"{k}.npz", h=v[0], d=v[1])
    np.save(out / "propagation_score.npy", res["_propagation_score"])
    (out / "info.json").write_text(json.dumps({"info": res["_info"], "features": res["_feature_names"]}, default=str))
    ctx.finish("baselines", {"models": [k for k in res if not k.startswith("_")]})


# ---------------------------------------------------------------- stage entry points (run_programme.py)

def run_pretrain(ctx: Ctx) -> None:
    import json as _json
    (ctx.run / "gpu").mkdir(parents=True, exist_ok=True)
    (ctx.run / "gpu" / "preflight.json").write_text(_json.dumps({"steps": ctx.steps, "note": "StoichNet 12x64, 16 conditions: 381 ms/step, 5.1 GB (measured)"}))
    stage_pretrain(ctx)


PRE = lambda ctx: ctx.run / "gpu" / "pretrain" / "backbone.pt"
MID = lambda ctx: ctx.run / "gpu" / "midtrain" / "from_pretrained" / "midtrained.pt"
MID0 = lambda ctx: ctx.run / "gpu" / "midtrain" / "from_scratch" / "midtrained.pt"


def run_d1(ctx: Ctx) -> None:
    stage_d1(ctx)


def run_midtrain(ctx: Ctx) -> None:
    stage_midtrain(ctx, PRE(ctx), "from_pretrained")
    ctx.finish("midtrain", {"checkpoint": str(MID(ctx))})


def run_d2(ctx: Ctx) -> None:
    stage_d2(ctx, MID(ctx))


def d1_train_hp(ctx: Ctx) -> dict:
    """Training hyper-parameters of the best StoichNet search trial (used by every from-scratch run, so the
    scratch regime, the wiring controls and the ablations share them exactly)."""
    s = json.loads((ctx.run / "gpu" / "d1" / "summary.json").read_text())["stoichnet"]["params"]
    return train_hp(ctx.cfg, lr=s["lr"], weight_decay=s["weight_decay"], batch_defects=s["batch_defects"], lambda_E=s["lambda_E"])


def d2_train_hp(ctx: Ctx) -> tuple[dict, float]:
    s = json.loads((ctx.run / "gpu" / "d2" / "summary.json").read_text())["params"]
    base = d1_train_hp(ctx)
    return dict(base, lr=s["lr"], weight_decay=s["weight_decay"], warmup=s["warmup"], lambda_E=s.get("lambda_E", base["lambda_E"])), s.get("layer_decay", 1.0)


def run_regimes(ctx: Ctx) -> None:
    bb = backbone_hp(ctx.cfg)
    hp0 = d1_train_hp(ctx)
    hp2, decay = d2_train_hp(ctx)
    pf = (lambda m: layer_decay_groups(m, hp2["lr"], decay)) if decay != 1.0 else None
    recs = []
    for s in range(3):
        recs.append(finetune(ctx, "regimes", f"scratch_s{s}", "stoichnet", bb, hp0, s))
    recs.append(finetune(ctx, "regimes", "pre_s0", "stoichnet", bb, hp0, 0, init=PRE(ctx)))
    for s in range(3):
        recs.append(finetune(ctx, "regimes", f"premid_s{s}", "stoichnet", bb, hp2, s, init=MID(ctx), params_fn=pf))
    best = best_regime(ctx)
    ctx.finish("regimes", {"best": best, "val": {r["name"]: r["best_val"] for r in recs}})


def best_regime(ctx: Ctx) -> str:
    """Pre-registered: between scratch and pre+mid (3 seeds each), the higher mean validation residual skill."""
    d = ctx.run / "gpu" / "regimes"
    mean = {}
    for reg in ("scratch", "premid"):
        vals = [json.loads((d / f"{reg}_s{s}" / "record.json").read_text())["best_val"] for s in range(3)]
        mean[reg] = float(np.mean(vals))
    return max(mean, key=mean.get)


def regime_init(ctx: Ctx, reg: str):
    if reg == "premid":
        hp2, decay = d2_train_hp(ctx)
        pf = (lambda m: layer_decay_groups(m, hp2["lr"], decay)) if decay != 1.0 else None
        return MID(ctx), hp2, pf
    return None, d1_train_hp(ctx), None


def run_controls(ctx: Ctx) -> None:
    bb, hp0 = backbone_hp(ctx.cfg), d1_train_hp(ctx)
    finetune(ctx, "controls", "rewired_s0", "stoichnet", bb, hp0, 0, graph=ctx.tg(variant="rewired", seed=0))
    finetune(ctx, "controls", "shuffled_s0", "stoichnet", bb, hp0, 0, atlas=shuffled_atlas(ctx.atlas(), 0))
    finetune(ctx, "controls", "rewired_s1", "stoichnet", bb, hp0, 1, graph=ctx.tg(variant="rewired", seed=1))
    finetune(ctx, "controls", "style2022_s0", "stoichnet", bb, hp0, 0, graph=ctx.tg(variant="2022"))
    best = best_regime(ctx)
    init, hp, pf = regime_init(ctx, best)
    finetune(ctx, "controls", "standard_exam_s0", "stoichnet", bb, hp, 0, atlas=ctx.atlas("standard"), init=init, params_fn=pf)
    ctx.finish("controls", {})


def run_families(ctx: Ctx) -> None:
    summ = json.loads((ctx.run / "gpu" / "d1" / "summary.json").read_text())
    for fam in ("gine", "gatv2", "hypergraph", "transformer", "deepsets", "stoichnet"):
        if fam not in summ:
            continue
        hpm, hpt, coef, norm = hp_from_trial(summ[fam]["params"], fam)
        finetune(ctx, "families", f"{fam}_best", fam, hpm, train_hp(ctx.cfg, **hpt), 0, graph=ctx.tg(variant=coef, norm=norm),
                 steps=100000, time_limit=ctx.cfg["model"]["run_minutes"] * 60)
    ctx.finish("families", {})


def run_strategies(ctx: Ctx) -> None:
    bb = backbone_hp(ctx.cfg)
    hp2, _ = d2_train_hp(ctx)
    for strat in ("last3", "lora", "frozen"):
        finetune(ctx, "strategies", strat, "stoichnet", bb, hp2, 0, init=MID(ctx), params_fn=lambda m, s=strat: apply_strategy(m, s))
    ctx.finish("strategies", {})


def run_ablations(ctx: Ctx) -> None:
    bb, hp0 = backbone_hp(ctx.cfg), d1_train_hp(ctx)
    for which in ("subsystem", "thermo", "gpr"):
        xr = ablation_features(ctx, which)
        finetune(ctx, "ablations", which, "stoichnet", bb, hp0, 0, graph=ctx.tg(xr=xr, tag=which), f_r=xr.shape[1])
    ctx.finish("ablations", {})


def distance_encoder(g, max_steps: int = 8):
    """Labeling trick (distance encoding, exploratory): for each condition, every reaction's hop distance to the
    perturbed set R on the reaction graph without currency metabolites: one-hot for 0-3 hops, a 4-6 bucket and
    1/(1+d); farther or unreachable -> zeros. Cached per reaction set."""
    from pku_wbm.screen import perturb
    adj = perturb.reaction_adjacency(g.S, perturb.currency_metabolites(g.S))
    n, cache = g.n_rxns, {}

    def fn(sp: dict) -> np.ndarray:
        R = tuple(sorted(int(r) for r in sp.get("rxns", [])))
        if R not in cache:
            f = np.zeros((n, 6), np.float32)
            if R:
                dist = perturb.bfs_distances(adj, R, max_steps)
                idx = np.fromiter(dist.keys(), int, len(dist))
                d = np.fromiter(dist.values(), int, len(dist))
                for k in range(4):
                    f[idx[d == k], k] = 1.0
                f[idx[(d >= 4) & (d <= 6)], 4] = 1.0
                f[idx, 5] = 1.0 / (1.0 + d)
            cache[R] = f
        return cache[R]
    return fn


def run_labeling(ctx: Ctx) -> None:
    """Exploratory (added during the run, DEVIATIONS.md): the backbone given the distance-to-R labeling, trained from
    scratch with the D1 training settings and the regimes' run length; scored like every other predictor."""
    from .train import common as TC
    TC.EXTRA_FN = distance_encoder(ctx.g())
    try:
        rec = finetune(ctx, "labeling", "distance_s0", "stoichnet", dict(backbone_hp(ctx.cfg), n_extra=6), d1_train_hp(ctx), 0)
    finally:
        TC.EXTRA_FN = None
    ctx.finish("labeling", {"val": rec["best_val"]})


def run_midonly(ctx: Ctx) -> None:
    stage_midtrain(ctx, None, "from_scratch")
    finetune(ctx, "regimes", "mid_s0", "stoichnet", backbone_hp(ctx.cfg), d1_train_hp(ctx), 0, init=MID0(ctx))
    ctx.finish("midonly", {})


def load_trained(ctx: Ctx, rec_dir: Path) -> nn.Module:
    sd = torch.load(rec_dir / "model.pt", map_location=DEVICE)
    m = make_model(ctx, sd["family"], sd["hp"])
    m.load_state_dict(sd["model"])
    return m


# ---------------------------------------------------------------- post-training (X9)

def _extra_closure_specs(atlas: Atlas, idx, rng, n_rxn: int, forbid: set) -> list[dict]:
    specs = defect_specs(atlas.defects, idx)
    for sp in specs:
        while True:
            r = int(rng.integers(n_rxn))
            if r not in forbid and r not in set(sp["rxns"]):
                break
        sp["extra_closed"] = [r]
    return specs


def violation_rate(ctx: Ctx, model: nn.Module, rows, n_extra: int = 3, seed: int = 11) -> float:
    """Share of (defect, arm, marker, extra closure) where closing one more reaction raises the prediction."""
    at, g = ctx.atlas(), ctx.tg()
    rng = np.random.default_rng(seed)
    out = torch.as_tensor(at.markers, device=DEVICE)
    forbid = set(at.markers.tolist()) | {ctx.g().biomass}
    hh, dd = predict_atlas(model, g, at.defects, rows, out, DEVICE)
    viol, total = 0, 0
    for _ in range(n_extra):
        extra = {}
        for i in rows:
            while True:
                r = int(rng.integers(ctx.g().n_rxns))
                if r not in forbid and r not in set(at.defects[i]["rxns"]):
                    break
            extra[i] = [r]
        h2, d2 = predict_atlas(model, g, at.defects, rows, out, DEVICE, extra_closed=extra)
        viol += int(((h2 > hh + 1e-3).sum() + (d2 > dd + 1e-3).sum()))
        total += h2.size + d2.size
    return viol / total


def run_posttrain(ctx: Ctx) -> None:
    out = ctx.stage_dir("posttrain")
    at, g = ctx.atlas(), ctx.tg()
    best = best_regime(ctx)
    src = ctx.run / "gpu" / "regimes" / f"{best}_s0"
    base = load_trained(ctx, src)
    report: dict[str, Any] = {"source": str(src)}
    report["violation_before"] = violation_rate(ctx, base, at.sets["val"])
    # (ii) LP-consistency: label-free monotonicity penalty on random extra closures
    rng = np.random.default_rng(ctx.cfg["seed"] + 21)
    forbid = set(at.markers.tolist()) | {ctx.g().biomass}
    outi = torch.as_tensor(at.markers, device=DEVICE)

    def penalty(model, step, rng=rng):
        idx = rng.choice(at.sets["train"], size=4, replace=False)
        sp0 = defect_specs(at.defects, idx)
        sp1 = _extra_closure_specs(at, idx, rng, ctx.g().n_rxns, forbid)
        c0 = conditions(sp0, g["n_rxn"], DEVICE)
        c1 = conditions(sp1, g["n_rxn"], DEVICE)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            y0 = model(g, c0, outi).float()
            y1 = model(g, c1, outi).float()
        return 10.0 * torch.relu(y1 - y0).mean()

    init, hp, pf = regime_init(ctx, best)
    rec = finetune(ctx, "posttrain", "consistency", "stoichnet", backbone_hp(ctx.cfg), dict(hp, warmup=20), 0,
                   model=base, steps=300, penalty=penalty, init_bias=False)
    cons = load_trained(ctx, out / "consistency")
    report["violation_after"] = violation_rate(ctx, cons, at.sets["val"])
    report["consistency_val"] = rec["best_val"]
    ctx.log(f"posttrain: monotonicity violations {report['violation_before']:.4f} -> {report['violation_after']:.4f}")
    # (iii) verifier-in-the-loop: active (ensemble disagreement) vs random acquisition of exact labels
    report["verifier"] = verifier_loop(ctx, best)
    # (iv) distillation into a sparse global surrogate (fidelity to the network, no test labels used)
    report["distillation"] = distill(ctx, best)
    (out / "report.json").write_text(json.dumps(report, indent=1, default=float))
    ctx.finish("posttrain", report)


def _pool(ctx: Ctx, n: int, seed: int) -> list[tuple[int, ...]]:
    from pku_wbm.screen import perturb
    g = ctx.g()
    at = ctx.atlas()
    wt = np.load(ctx.run / "wt_solutions.npz")
    active = (np.abs(wt["V"]) > 1e-9).any(axis=0)
    excl = np.zeros(g.n_rxns, bool)
    sp_ = json.loads((ctx.run / "splits.json").read_text())["redhuman"]["sets"]
    for k in ("val", "test_b", "test_c", "exam", "quarantine", "unlabelled"):
        for i in sp_[k]:
            excl[at.defects[i]["rxns"]] = True
    exam_subs = set(ctx.cfg["exam"]["subsystems"])
    excl |= np.array([s in exam_subs for s in g.rxn_subsystem])
    from pku_wbm.screen.protocol import Network
    excl[np.flatnonzero(g.Xr[:, 7] > 0)] = True            # boundary
    excl[g.biomass] = True
    adj = perturb.reaction_adjacency(g.S, perturb.currency_metabolites(g.S))
    return perturb.sample_sets(adj, active & ~excl, n, (1, 6), seed)


def _label(ctx: Ctx, spec: list[dict], tag: str) -> dict:
    out = ctx.stage_dir("posttrain") / "labels"
    out.mkdir(exist_ok=True)
    sp = out / f"{tag}.json"
    res = out / f"{tag}.npz"
    if not res.exists():
        sp.write_text(json.dumps(spec))
        root = Path(__file__).resolve().parents[2]
        cmd = ["uv", "run", "--no-sync", "python", "-m", "pku_wbm.screen.stages", "label", "--config",
               str(ctx.run / "config.yaml"), "--run", str(ctx.run), "--spec", str(sp), "--out", str(res)]
        subprocess.run(cmd, cwd=root, check=True, capture_output=True)
    d = np.load(res)
    return {k: d[k] for k in d.files}


def verifier_loop(ctx: Ctx, best: str, rounds: int = 2, per_round: int = 500, per_markers: int = 8) -> dict:
    at, g = ctx.atlas(), ctx.tg()
    pool = _pool(ctx, 3000, ctx.cfg["seed"] + 31)
    members = [load_trained(ctx, ctx.run / "gpu" / "regimes" / f"{best}_s{s}") for s in range(3)]
    outi = torch.as_tensor(at.markers, device=DEVICE)
    rng = np.random.default_rng(ctx.cfg["seed"] + 32)
    results = {}
    for strategy in ("active", "random"):
        model = load_trained(ctx, ctx.run / "gpu" / "regimes" / f"{best}_s0")
        acquired: list[tuple[list[int], np.ndarray, np.ndarray]] = []
        used = set()
        curve = [{"lps": 0, "val": val_metrics(at.h[at.sets["val"]], at.d[at.sets["val"]],
                                               *predict_atlas(model, g, at.defects, at.sets["val"], outi, DEVICE), at.c)["residual_skill"]}]
        for r in range(rounds):
            cand = [i for i in range(len(pool)) if i not in used]
            if strategy == "active":
                stds = []
                for k in range(0, len(cand), 32):
                    part = cand[k:k + 32]
                    cond = conditions([{"rxns": list(pool[i]), "arm": 1} for i in part], g["n_rxn"], DEVICE)
                    with torch.no_grad(), torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                        ys = torch.stack([m(g, cond, outi).float() for m in members])
                    stds.append(ys.std(0).T.cpu().numpy())
                S = np.concatenate(stds)
                order = np.argsort(-S.mean(1))[:per_round]
                pick = [cand[q] for q in order]
                mk = [np.argsort(-S[q])[:per_markers] for q in order]
            else:
                pick = rng.choice(cand, size=per_round, replace=False).tolist()
                mk = [rng.choice(len(at.markers), per_markers, replace=False) for _ in pick]
            used.update(pick)
            spec = [{"rxns": list(map(int, pool[i])), "type": "closed", "markers": [int(at.markers[a]) for a in m]} for i, m in zip(pick, mk)]
            lab = _label(ctx, spec, f"{strategy}_r{r}")
            pos = {int(j): a for a, j in enumerate(lab["markers"])}
            for q, (i, m) in enumerate(zip(pick, mk)):
                y = np.full(len(at.markers), np.nan)
                for a in m:
                    y[a] = lab["values"][q, pos[int(at.markers[a])]]
                acquired.append((list(map(int, pool[i])), y, np.ones(1)))

            def extra(step, acq=acquired):
                sel = rng.choice(len(acq), size=min(8, len(acq)), replace=False)
                cond = conditions([{"rxns": acq[q][0], "arm": 1} for q in sel], g["n_rxn"], DEVICE)
                Y = torch.as_tensor(np.stack([acq[q][1] for q in sel]).T, device=DEVICE, dtype=torch.float32)
                with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                    yh = model(g, cond, outi).float()
                mask = torch.isfinite(Y)
                return ((yh - torch.nan_to_num(Y)) ** 2 * mask).sum() / mask.sum().clamp(min=1)

            init, hp, _ = regime_init(ctx, best)
            res = fit(model, g, at, at.sets["train"], at.sets["val"], 300, dict(hp, warmup=20), DEVICE, ctx.cfg["seed"] + r,
                      init_bias=False, extra_batches=extra, log=lambda s: None)
            model.load_state_dict(res["best_state"])
            curve.append({"lps": len(acquired) * per_markers, "val": res["best_val"]})
            ctx.log(f"verifier/{strategy} round {r}: {len(acquired)} perturbations ({len(acquired) * per_markers} exact values) -> val skill {res['best_val']:.4f}")
        hh, dd = predict_atlas(model, g, at.defects, list(range(len(at.defects))), outi, DEVICE)
        d_ = ctx.stage_dir("posttrain") / f"verifier_{strategy}"
        d_.mkdir(exist_ok=True)
        np.savez(d_ / "pred.npz", h=hh, d=dd)
        results[strategy] = curve
    return results


def distill(ctx: Ctx, best: str) -> dict:
    from sklearn.linear_model import LassoCV
    from .baselines import pair_features
    at = ctx.atlas()
    preds = [np.load(ctx.run / "gpu" / "regimes" / f"{best}_s{s}" / "pred.npz") for s in range(3)]
    h = np.mean([p["h"] for p in preds], 0)
    d = np.mean([p["d"] for p in preds], 0)
    Eh = at.E(d - h)
    cache = ctx.run / "gpu" / "cache" / "pair_features.npz"            # same graph and atlas as the baselines stage
    if cache.exists():
        z = np.load(cache)
        X, names = z["X"], [str(x) for x in z["names"]]
    else:
        X, names = pair_features(ctx.g(), at)
    tr, va = np.array(at.sets["train"]), np.array(at.sets["val"])
    F = X.shape[-1]
    mu, sd = X[tr].reshape(-1, F).mean(0), X[tr].reshape(-1, F).std(0) + 1e-9
    Z = (X - mu) / sd
    model = LassoCV(cv=3, alphas=12, max_iter=3000).fit(Z[tr].reshape(-1, F), Eh[tr].reshape(-1))
    fid = {}
    for name in ("val", "test_b", "test_c"):
        rows = np.array(at.sets[name])
        pr = model.predict(Z[rows].reshape(-1, F))
        fid[name] = M.r2(Eh[rows].reshape(-1), pr)
    coef = sorted(zip(names, model.coef_), key=lambda x: -abs(x[1]))[:15]
    return {"fidelity_r2": fid, "alpha": float(model.alpha_), "nonzero": int((model.coef_ != 0).sum()),
            "top": [(n, float(c)) for n, c in coef]}


# ---------------------------------------------------------------- Human-GEM transfer (X10)

def run_humangem(ctx: Ctx) -> None:
    out = ctx.stage_dir("humangem")
    gh = ctx.tg("humangem")
    ah = ctx.atlas(kind="humangem")
    best = best_regime(ctx)
    src = ctx.run / "gpu" / "regimes" / f"{best}_s0"
    outh = torch.as_tensor(ah.markers, device=DEVICE)
    allidx = list(range(len(ah.defects)))
    sp_ = json.loads((ctx.run / "splits.json").read_text())["humangem"]
    # zero-shot: the redHUMAN-trained network on the Human-GEM graph; marker biases unknown -> mean bias per arm
    m = load_trained(ctx, src)
    mean_bias = m.bias.detach().mean(0, keepdim=True).expand(len(ah.markers), 2).clone()
    m.bias = nn.Parameter(mean_bias)
    hh, dd = predict_atlas(m, gh, ah.defects, allidx, outh, DEVICE)
    (out / "zero_shot").mkdir(exist_ok=True)
    np.savez(out / "zero_shot" / "pred.npz", h=hh, d=dd)
    pool = sp_["pool_order"]
    log = {}
    for k in ctx.cfg["splits"]["humangem"]["few_shot_k"]:
        train = pool[:k]
        val = pool[k:k + 20] if len(pool) >= k + 20 else pool[-10:]
        at_k = copy.copy(ah)
        at_k.sets = {**ah.sets, "train": train, "val": val}
        for init_name in ("transfer", "scratch"):
            name = f"k{k}_{init_name}"
            if (out / name / "record.json").exists():
                continue
            model = load_trained(ctx, src) if init_name == "transfer" else make_model(ctx, "stoichnet", backbone_hp(ctx.cfg))
            model.bias = nn.Parameter(torch.zeros(len(ah.markers), 2, device=DEVICE))
            rec = finetune(ctx, "humangem", name, "stoichnet", backbone_hp(ctx.cfg), dict(d1_train_hp(ctx), warmup=20,
                           batch_defects=min(8, k), eval_every=50), 0, atlas=at_k, graph=gh, steps=300, model=model)
            log[name] = rec["best_val"]
    ctx.finish("humangem", log)


def run_baselines(ctx: Ctx) -> None:
    stage_baselines(ctx)


# ---------------------------------------------------------------- freeze

def prediction_files(ctx: Ctx) -> dict[str, str]:
    files = {}
    for p in sorted((ctx.run / "gpu").glob("*/*/pred.npz")):
        files[f"{p.parent.parent.name}/{p.parent.name}"] = str(p)
    for p in sorted((ctx.run / "gpu" / "baselines").glob("*.npz")):
        files[f"baselines/{p.stem}"] = str(p)
    for p in sorted((ctx.run / "gpu" / "baselines_trainonly").glob("*.npz")):      # sensitivity comparators (no refit)
        files[f"baselines_trainonly/{p.stem}"] = str(p)
    return files


def run_freeze(ctx: Ctx) -> None:
    files = prediction_files(ctx)
    EV.freeze(ctx.run, {"predictions": files, "best_regime": best_regime(ctx),
                        "decisions": {"best_regime_rule": "higher mean validation residual skill, scratch vs premid (3 seeds)",
                                      "d1": json.loads((ctx.run / "gpu" / "d1" / "summary.json").read_text()),
                                      "d2": json.loads((ctx.run / "gpu" / "d2" / "summary.json").read_text())}})
    ctx.finish("freeze", {"n_predictions": len(files)})


# ---------------------------------------------------------------- interpretability (X12, X14)

def run_interpret(ctx: Ctx) -> None:
    from .interpret import run as IR
    from .models.sparsegate import SparseGateNet
    out = ctx.stage_dir("interpret")
    best = best_regime(ctx)
    models = {f"s{s}": load_trained(ctx, ctx.run / "gpu" / "regimes" / f"{best}_s{s}") for s in range(3)}
    for m in models.values():
        m.eval()
    torch.manual_seed(123)
    untrained = make_model(ctx, "stoichnet", backbone_hp(ctx.cfg)).eval()
    at = ctx.atlas()
    tr = at.sets["train"]
    ybar = np.stack([np.nanmean(at.h[tr], 0), np.nanmean(at.d[tr], 0)], 1)
    untrained.init_bias(torch.as_tensor(np.nan_to_num(ybar, nan=1.0), device=DEVICE, dtype=torch.float32))
    gat = None
    gdir = ctx.run / "gpu" / "families" / "gatv2_best"
    if (gdir / "model.pt").exists():
        gat = load_trained(ctx, gdir).eval()
        # the GATv2 run may use another coefficient variant; attention is read on the default graph's structure
    report: dict[str, Any] = {"best_regime": best}
    expl, store = IR.explain(ctx, models, untrained, gat)
    report["explain"] = expl
    np.savez(out / "attributions.npz", **{f"{p}_{k}": v for p, d in store.items() for k, v in d.items()})
    # self-explaining sparse-gate model (from scratch, same steps, L0 penalty)
    bb = backbone_hp(ctx.cfg)
    sg = SparseGateNet(ctx.g().Xr.shape[1], ctx.g().Xm.shape[1], len(at.markers), bb["width"], bb["layers"]).to(DEVICE)
    lam = 0.05

    def l0(model, step):
        return lam * model.last_open.mean() if model.last_open is not None else torch.zeros((), device=DEVICE)

    rec = finetune(ctx, "interpret", "sparsegate", "sparsegate", bb, d1_train_hp(ctx), 0, model=sg, penalty=l0, save=False)
    report["sparsegate"] = {"best_val": rec["best_val"], "steps": rec["steps"]}
    report["sparsegate"].update(sparsegate_scores(ctx, sg))
    # mechanistic analyses on the best model, its scratch twin and the untrained network
    twin = load_trained(ctx, ctx.run / "gpu" / "regimes" / ("scratch_s0" if best == "premid" else "premid_s0")).eval()
    report["probes"] = {"best": IR.probes(ctx, models["s0"], "best"), "twin": IR.probes(ctx, twin, "twin"),
                        "untrained": IR.probes(ctx, untrained, "untrained")}
    report["logit_lens"] = IR.logit_lens(ctx, models["s0"])
    report["patching"] = IR.patching(ctx, models["s0"])
    report["sae"] = IR.sae(ctx, models["s0"])
    report["embedding"] = embedding_atlas(ctx, models["s0"], out)
    report["cka"] = {"best_vs_twin": IR.cka_grid(ctx, models["s0"], twin), "best_vs_untrained": IR.cka_grid(ctx, models["s0"], untrained),
                     "seed0_vs_seed1": IR.cka_grid(ctx, models["s0"], models["s1"])}
    (out / "report.json").write_text(json.dumps(report, default=float))
    ctx.finish("interpret", {"pairs": len(expl["pairs"])})


@torch.no_grad()
def sparsegate_scores(ctx: Ctx, sg) -> dict:
    from .interpret.run import PairCtx, score_method
    sg.eval()
    at, g = ctx.atlas(), ctx.tg()
    l4 = np.load(ctx.run / "l4.npz")
    pairs = json.loads((ctx.run / "l4_pairs.json").read_text())["pairs"]
    thr = ctx.cfg["evaluation"]["explanation_delta"]
    s_true = at.d - at.h
    aurocs, open_frac = [], []
    for p, (i, a) in enumerate(pairs):
        sel = l4["pair"] == p
        cands, kinds = l4["candidate"][sel], l4["kind"][sel]
        infeas = (l4["prov_h"][sel] == 4) | (l4["prov_d"][sel] == 4)
        truth = s_true[i, a] - (l4["d"][sel] - l4["h"][sel])
        pc = PairCtx(at, g, i, a)
        sg(g, pc.cond(), pc.out)
        z = sg.last_gates.float().mean(1).cpu().numpy()
        open_frac.append(float((z > 0.5).mean()))
        aurocs.append(score_method(z[cands], truth, infeas, kinds, thr)["auroc"])
    return {"gate_auroc_median": float(np.nanmedian(aurocs)), "gate_auroc": aurocs, "open_fraction": float(np.mean(open_frac))}


# ---------------------------------------------------------------- locked evaluation and verdict

def run_evaluate(ctx: Ctx) -> None:
    frozen = EV.require_frozen(ctx.run)
    out = ctx.stage_dir("evaluate")
    cfg, at = ctx.cfg, ctx.atlas()
    sp = json.loads((ctx.run / "splits.json").read_text())["redhuman"]
    twins = np.asarray(sp["label_leader"])
    prov_D = np.load(ctx.run / "atlas_redhuman.npz")["prov_D"]
    thr, nb, seed = cfg["evaluation"]["response_threshold"], cfg["evaluation"]["bootstrap"], cfg["seed"]
    E_true = at.E()
    files = frozen["predictions"]
    P = {k: np.load(v) for k, v in files.items()}
    # single-cell predictions only (Human-GEM runs have their own atlas and are scored in T1)
    hd = {k: (v["h"], v["d"]) for k, v in P.items() if not k.startswith("humangem/") and v["h"].shape == at.h.shape}
    best = frozen["best_regime"]
    groups = {"scratch": [f"regimes/scratch_s{s}" for s in range(3)], "premid": [f"regimes/premid_s{s}" for s in range(3)]}
    Ep = {k: [at.E(d - h)] for k, (h, d) in hd.items()}
    for gname, members in groups.items():
        Ep[gname] = [at.E(hd[m][1] - hd[m][0]) for m in members if m in hd]
    prop = np.load(ctx.run / "gpu" / "baselines" / "propagation_score.npy")
    Ep["propagation"] = [prop]
    sets = {"test_b": at.sets["test_b"], "test_c": at.sets["test_c"], "val": at.sets["val"]}
    dis = [i for i in at.sets["test_b"] + at.sets["test_c"] if sp["nearest_train"].get(str(i), 1) < cfg["splits"]["dissimilar_cosine"]]
    sets["dissimilar"] = dis
    res: dict[str, Any] = {"best_regime": best, "set_sizes": {k: len(v) for k, v in sets.items()}}
    # per-predictor metrics (network groups: per seed, then averaged)
    table = {}
    for name, (h, d) in hd.items():
        table[name] = {sname: EV.set_metrics(at, rows, h, d, twins, prov_D, thr) for sname, rows in sets.items()}
    res["metrics"] = table
    # C0 calibration
    oracle = {s: {"skill": M.residual_skill(E_true[r], E_true[r]), "ap": M.response_ap(E_true[r], E_true[r], thr),
                  "triage_oracle": M.triage(at.d[r], at.d[r], prov_D[r] != 2)["oracle"]} for s, r in sets.items()}
    res["C0"] = {"oracle": oracle,
                 "no_effect_skill": table["baselines/no_effect"]["test_b"]["residual_skill"],
                 "train_mean_skill": table["baselines/train_mean"]["test_b"]["residual_skill"],
                 "train_mean_ap": table["baselines/train_mean"]["test_b"]["response_ap"],
                 "positive_rate": table["baselines/train_mean"]["test_b"]["positive_rate"]}
    res["C0"]["pass"] = bool(abs(oracle["test_b"]["skill"] - 1) < 1e-9 and abs(oracle["test_b"]["ap"] - 1) < 1e-9
                             and abs(res["C0"]["train_mean_skill"]) < 0.05)
    trees = ["baselines/ridge", "baselines/rf", "baselines/hgb", "baselines/subsystem_mean"]
    # H1: best regime vs the best cheap predictor (Test B; Test C and dissimilar reported the same way)
    res["H1"] = {s: {m: EV.compare(E_true, sets[s], Ep, best, trees + (["propagation"] if m == "response_ap" else []), m, nb, seed, thr)
                     for m in ("residual_skill", "response_ap")} for s in ("test_b", "test_c", "dissimilar")}
    res["H1"]["pass"] = all(res["H1"]["test_b"][m]["pass"] for m in ("residual_skill", "response_ap"))
    # sensitivity (reported, not a criterion): the same trees fit on the training defects only, as the networks are
    tro = [f"baselines_trainonly/{k}" for k in ("ridge", "rf", "hgb") if f"baselines_trainonly/{k}" in hd]
    if tro:
        res["H1_sensitivity_trainonly"] = {
            s: {m: EV.compare(E_true, sets[s], Ep, best, tro + ["baselines/subsystem_mean"] + (["propagation"] if m == "response_ap" else []),
                              m, nb, seed, thr) for m in ("residual_skill", "response_ap")} for s in ("test_b", "test_c")}
    # exploratory (added during the run): the distance-labeled backbone against the scratch network and the trees
    if "labeling/distance_s0" in hd:
        res["exploratory_labeling"] = {
            s: {"vs_scratch": EV.compare(E_true, sets[s], Ep, "labeling/distance_s0", ["scratch"], "residual_skill", nb, seed, thr),
                "vs_trees": EV.compare(E_true, sets[s], Ep, "labeling/distance_s0", trees + tro, "residual_skill", nb, seed, thr)}
            for s in ("test_b", "test_c")}
    # H2: from-scratch network vs wiring controls
    ctrls = ["controls/rewired_s0", "controls/rewired_s1", "controls/shuffled_s0"]
    res["H2"] = {m: EV.compare(E_true, sets["test_b"], Ep, "scratch", ctrls, m, nb, seed, thr) for m in ("residual_skill", "response_ap")}
    seed_vals = {m: [M.residual_skill(E_true[sets["test_b"]], e[sets["test_b"]]) if m == "residual_skill" else
                     M.response_ap(E_true[sets["test_b"]], e[sets["test_b"]], thr) for e in Ep["scratch"]] for m in ("residual_skill", "response_ap")}
    res["H2"]["every_seed_beats_each_control"] = all(
        min(seed_vals[m]) > max(res["H2"][m]["point"][c] for c in ctrls) for m in ("residual_skill", "response_ap"))
    res["H2"]["pass"] = all(res["H2"][m]["pass"] for m in ("residual_skill", "response_ap")) and res["H2"]["every_seed_beats_each_control"]
    res["C3"] = {"style2022_vs_scratch": {m: EV.compare(E_true, sets["test_b"], Ep, "scratch", ["controls/style2022_s0"], m, nb, seed, thr)
                                          for m in ("residual_skill", "response_ap")}}
    # H3: strict PKU exam (per seed; passes when at least 2 of 3 seeds pass) and comparators
    named = {k: int(v) for k, v in sp["named"].items()}
    exams = {}
    for name in groups[best] + ["controls/standard_exam_s0"] + trees + ["baselines/train_mean"]:
        h, d = hd[name]
        exams[name] = EV.pku_exam(at, h, d, named, cfg, twins, at.sets["train"])
    res["H3"] = {"exams": exams, "seeds_passed": sum(exams[m]["passed"] for m in groups[best])}
    res["H3"]["pass"] = res["H3"]["seeds_passed"] >= 2
    # H4: pre + mid vs scratch
    res["H4"] = EV.compare(E_true, sets["test_b"], Ep, "premid", ["scratch"], "residual_skill", nb, seed, thr)
    res["H4"]["pass"] = res["H4"]["pass"]
    # H5 from the interpretability report
    rep = json.loads((ctx.run / "gpu" / "interpret" / "report.json").read_text())
    res["H5"] = h5(rep, cfg)
    # T1: Human-GEM few-shot transfer at k = 30
    res["T1"] = t1(ctx)
    # triage and conformal coverage (best regime, seed 0 / ensemble)
    h0, d0 = hd[groups[best][0]]
    tb = sets["test_b"]
    res["triage"] = {"best": M.triage(at.d[tb], d0[tb], prov_D[tb] != 2),
                     **{t: M.triage(at.d[tb], hd[t][1][tb], prov_D[tb] != 2) for t in trees}}
    best_tree = max(trees, key=lambda t: table[t]["val"]["residual_skill"])
    res["C6"] = {"pass": bool(res["triage"]["best"]["recall"] >= cfg["criteria"]["C6_recall_vs_oracle"] * res["triage"]["best"]["oracle"]
                              and res["triage"]["best"]["recall"] >= res["triage"][best_tree]["recall"]), "best_tree": best_tree}
    ens_h = np.mean([hd[m][0] for m in groups[best]], 0)
    ens_d = np.mean([hd[m][1] for m in groups[best]], 0)
    va = at.sets["val"]
    q = {arm: float(np.nanquantile(np.abs(np.r_[(at.h if arm == "h" else at.d)[va] - (ens_h if arm == "h" else ens_d)[va]].ravel()), 0.9)) for arm in ("h", "d")}
    cov = {arm: float(np.nanmean(np.abs((at.h if arm == "h" else at.d)[tb] - (ens_h if arm == "h" else ens_d)[tb]) <= q[arm])) for arm in ("h", "d")}
    res["conformal"] = {"q90": q, "coverage_test_b": cov}
    res["verdict"] = verdict(res)
    (out / "results.json").write_text(json.dumps(res, indent=1, default=float))
    ctx.log(f"evaluate: C0 {res['C0']['pass']}, H1 {res['H1']['pass']}, H2 {res['H2']['pass']}, H3 {res['H3']['pass']}, "
            f"H4 {res['H4']['pass']}, H5 {res['H5']['pass']}, T1 {res['T1'].get('pass')}, C6 {res['C6']['pass']} -> {res['verdict']}")
    ctx.finish("evaluate", {"verdict": res["verdict"]})


def h5(rep: dict, cfg: dict) -> dict:
    cr = cfg["criteria"]
    pairs = rep["explain"]["pairs"]
    tr_auc = [p["truth_row"]["auroc"] for p in pairs]
    tr_sp = [p["truth_row"]["spearman_responders"] for p in pairs]
    methods = ["gradxinput_s0", "saliency_s0", "ig_s0", "occlusion_s0", "cfmask_s0", "attention_gatv2"]
    med = {m: float(np.nanmedian([p["methods"][m]["auroc"] for p in pairs if m in p["methods"]])) for m in methods
           if any(m in p["methods"] for p in pairs)}
    refs = {r: float(np.nanmedian([p["methods"][r]["auroc"] for p in pairs])) for r in ("random", "topology_ppr", "topology_degree")}
    best_m = max(med, key=med.get)
    rng = np.random.default_rng(0)
    diffs = []
    for _ in range(2000):
        idx = rng.integers(0, len(pairs), len(pairs))
        b = np.nanmedian([pairs[i]["methods"][best_m]["auroc"] for i in idx if best_m in pairs[i]["methods"]])
        r = max(np.nanmedian([pairs[i]["methods"][x]["auroc"] for i in idx]) for x in refs)
        diffs.append(b - r)
    untr = float(np.nanmedian([p["methods"]["gradxinput_untrained"]["auroc"] for p in pairs]))
    jac = float(np.nanmedian([p["top30_jaccard"] for p in pairs]))
    out = {"truth_row_auroc_median": float(np.nanmedian(tr_auc)), "truth_row_spearman_median": float(np.nanmedian(tr_sp)),
           "method_auroc_median": med, "references": refs, "best_method": best_m, "best_vs_refs_ci": list(M.ci(np.array(diffs))),
           "untrained_gradxinput": untr, "top30_jaccard": jac}
    out["pass"] = bool(out["truth_row_auroc_median"] >= cr["H5_truth_auroc"] and out["truth_row_spearman_median"] >= cr["H5_truth_spearman"]
                       and med[best_m] >= cr["H5_method_auroc"] and out["best_vs_refs_ci"][0] > 0
                       and jac >= cr["H5_jaccard"] and med.get("gradxinput_s0", 0) - untr >= cr["H5_untrained_gap"])
    return out


def t1(ctx: Ctx) -> dict:
    d = ctx.run / "gpu" / "humangem"
    if not (d / "k30_transfer" / "pred.npz").exists():
        return {"pass": None, "note": "not run"}
    ah = ctx.atlas(kind="humangem")
    E = ah.E()
    test = ah.sets["test_b"]
    Ep = {}
    for name in ("zero_shot", "k10_transfer", "k10_scratch", "k30_transfer", "k30_scratch", "k100_transfer", "k100_scratch"):
        f = d / name / "pred.npz"
        if f.exists():
            p = np.load(f)
            Ep[name] = [ah.E(p["d"] - p["h"])]
    res = {name: {"residual_skill": M.residual_skill(E[test], e[0][test]), "response_ap": M.response_ap(E[test], e[0][test])} for name, e in Ep.items()}
    cmp_ = EV.compare(E, test, Ep, "k30_transfer", ["k30_scratch"], "residual_skill", 2000, ctx.cfg["seed"])
    return {"settings": res, "k30": cmp_, "pass": cmp_["pass"]}


def verdict(res: dict) -> str:
    if not res["C0"]["pass"]:
        return "metrics failed calibration: fix before reading"
    if not res["H1"]["pass"]:
        return "the network does not beat cheap predictors: use the exact table plus trees"
    if not res["H2"]["pass"]:
        return "the network beats cheap predictors but not the wiring controls: it uses features, not wiring"
    if not res["H3"]["pass"]:
        return "generalises within the training distribution but fails the strict PKU exam: interpolation only"
    v = "go on to whole-body transfer"
    if not res["H5"]["pass"]:
        v += " (no mechanism claims: explanations not confirmed by the solver)"
    return v


def embedding_atlas(ctx: Ctx, model, out: Path) -> dict:
    """UMAP of every node's final-layer embedding (wild-type condition): the network as the model sees it."""
    import umap
    from .interpret import run as IR
    hidden, hm_all = IR.hidden_states(model, ctx.tg(), [{"rxns": [], "arm": 1}])
    g = ctx.g()
    X = np.r_[hidden[-1][:, 0].float().cpu().numpy(), hm_all[-1][:, 0].float().cpu().numpy()]
    Z = umap.UMAP(n_neighbors=15, min_dist=0.15, random_state=0).fit_transform(X)
    kind = np.r_[np.zeros(g.n_rxns, int), np.ones(g.n_mets, int)]
    sc = np.array([IR.superclass(x) for x in g.rxn_subsystem] + ["Other"] * g.n_mets)
    mod = {"Phenylalanine metabolism", "Tyrosine metabolism", "Tetrahydrobiopterin metabolism"}
    hl = np.array([j for j, x in enumerate(g.rxn_subsystem) if x in mod])
    np.savez(out / "embedding.npz", Z=Z, kind=kind, superclass=sc, highlight=hl)
    ctx.log(f"embedding atlas: {len(Z):,} nodes")
    return {"nodes": int(len(Z))}


def run_figures(ctx: Ctx) -> None:
    from .figures import fig1, fig2, results_figs
    import os
    out = Path(os.environ.get("PKU_POC_FIGURES") or (Path(__file__).resolve().parents[1] / "figures"))
    fig2.make(ctx.run, out)
    fig1.make(ctx.run, out)
    results_figs.make_all(ctx.run, out)
    ctx.finish("figures", {"dir": str(out)})
