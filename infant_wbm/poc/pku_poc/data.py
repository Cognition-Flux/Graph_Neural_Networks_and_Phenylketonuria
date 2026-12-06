"""Labels and graphs of a programme run, in model-ready form (numpy; torch conversion lives in train/common.py)."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

from pku_wbm.io.matlab import load_mat_model
from pku_wbm.screen import protocol as P
from pku_wbm.screen import stages as ST

from .graph import GraphData, build_graph


def run_cfg(run: Path) -> dict[str, Any]:
    return ST.load_cfg(Path(run) / "config.yaml")


@lru_cache(maxsize=4)
def load_graph(run: str, kind: str) -> GraphData:
    run = Path(run)
    cfg = run_cfg(run)
    if kind in ("redhuman", "humangem"):
        net, lb, ub, f = ST.setup_network(cfg, kind)
        nj = run / f"network_{kind}.json"
        info = json.loads(nj.read_text()) if nj.exists() else {"markers": [], "W_markers": []}
        m = net.fields
        formulas = _strs(m.get("metFormulas"), net.n_mets)
        charges = _nums(m.get("metCharges", m.get("metCharge")), net.n_mets)
        ec = _strs(m.get("rxnECNumbers", m.get("eccodes")), net.n_rxns)
        g = build_graph(kind, net.S, net.rxns, net.mets, lb, ub, net.biomass, net.ex, formulas, charges, ec,
                        info["markers"], info["W_markers"], net.subsystems)
        g.extra.update(growth_max=f, lb=lb, ub=ub, rules=net.rules, met_names=net.met_names)
        return g
    if kind == "wholebody":
        mod = load_mat_model(ST.raw_dir() / cfg["networks"]["wholebody"]["path"])
        lb = np.where(mod.lb <= -1e5, -np.inf, mod.lb).astype(float)
        ub = np.where(mod.ub >= 1e5, np.inf, mod.ub).astype(float)
        S = mod.S.tocsc()
        nnz = np.diff(S.indptr)
        biomass = mod.rxn("Whole_body_objective_rxn")
        ex = np.flatnonzero(nnz == 1)
        g = build_graph(kind, S, mod.rxns, mod.mets, lb, ub, biomass, ex, mod.str_field("metFormulas") or [""] * mod.n_mets,
                        _nums(mod.fields.get("metCharges"), mod.n_mets), mod.str_field("rxnECNumbers"), [], [],
                        mod.str_field("subSystems") or [""] * mod.n_rxns)
        g.extra.update(lb=lb, ub=ub)
        return g
    raise ValueError(kind)


def _strs(x, n: int) -> list[str]:
    if x is None:
        return [""] * n
    from pku_wbm.io.matlab import to_str_list
    return to_str_list(x)


def _nums(x, n: int) -> np.ndarray | None:
    if x is None:
        return None
    a = np.asarray(x, float).ravel()
    return a if len(a) == n else None


@dataclass
class Atlas:
    """Normalised two-arm labels over (defect, marker) with splits and the training-fitted decomposition."""

    defects: list[dict]
    h: np.ndarray
    d: np.ndarray
    markers: np.ndarray
    marker_mets: list[str]
    sets: dict[str, list[int]]
    c: np.ndarray
    split: dict[str, Any]
    kind: str = "redhuman"
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def s(self) -> np.ndarray:
        return self.d - self.h

    def E(self, s: np.ndarray | None = None) -> np.ndarray:
        s = self.s if s is None else s
        cc = float(self.c @ self.c)
        alpha = np.nan_to_num(s) @ self.c / cc
        return s - np.outer(alpha, self.c)

    def alpha(self, s: np.ndarray | None = None) -> np.ndarray:
        s = self.s if s is None else s
        return np.nan_to_num(s) @ self.c / float(self.c @ self.c)


def load_atlas(run: str | Path, kind: str = "redhuman", regime: str = "strict") -> Atlas:
    run = Path(run)
    info, h, d, markers = ST.atlas_normalised(ST.Run(run, run / "config.yaml"), kind)
    split_all = json.loads((run / "splits.json").read_text())
    sp_ = split_all[kind]
    if kind == "redhuman":
        sets = dict(sp_["sets"])
        if regime == "standard":
            sets = dict(sets)
            sets["train"] = sp_["standard_exam"]["train"]
            sets["exam"] = sp_["standard_exam"]["exam"]
            sets["quarantine"] = []
    else:
        sets = {"train": [], "val": [], "test_b": sp_["test"], "exam": sp_["exam"], "pool": sp_["pool_order"]}
    mets = info["marker_mets"][: len(markers)]
    if "label_leader" in sp_:
        lead = np.asarray(sp_["label_leader"])
        named = set(sp_.get("named", {}).values())
        sets = {k: [i for i in v if lead[i] == i or (k == "exam" and i in named)] for k, v in sets.items()}
    s = d - h
    tr = sets.get("train") or []
    ref = tr if tr else sets.get("pool", [])            # Human-GEM: generic profile from the pool, never the test set
    c = np.nanmean(s[ref], axis=0)
    return Atlas(defects=info["defects"], h=h, d=d, markers=np.asarray(markers), marker_mets=mets, sets=sets,
                 c=c, split=sp_, kind=kind)


@dataclass
class Perturbations:
    """L2: random closures/forcings with labels on a subset of markers (+ growth)."""

    rxns: list[list[int]]
    kind: list[str]
    s: np.ndarray
    z: np.ndarray
    markers: np.ndarray       # objective reactions (panel + biomass)
    y: np.ndarray             # normalised values, NaN where not requested or infeasible
    infeasible: np.ndarray


def load_perturbations(run: str | Path) -> Perturbations:
    run = Path(run)
    a = np.load(run / "l2.npz")
    meta = json.loads((run / "l2.json").read_text())["perturbations"]
    y = a["values"] / a["W"][None, :]
    prov = a["prov"]
    y = np.where(np.isin(prov, [1, 2, 3]), y, np.nan)
    infeasible = (prov == 4).any(axis=1)
    return Perturbations(rxns=[m["rxns"] for m in meta], kind=[m["type"] for m in meta],
                         s=np.array([m["s"] for m in meta], float),
                         z=np.array([m["z"] if m["z"] is not None else np.nan for m in meta], float),
                         markers=a["markers"], y=np.clip(y, -1, 1), infeasible=infeasible)


def load_l6(run: str | Path) -> dict[str, np.ndarray]:
    a = np.load(Path(run) / "l6.npz")
    return {k: a[k] for k in a.files}
