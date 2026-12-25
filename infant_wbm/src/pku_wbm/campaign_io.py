"""Files shared by the parts of the Human-GEM sampling: instances, sampled runs and safe writing.

An instance is everything a sampler needs, frozen on disk; the sampler never reads the code or tables under edition:

    results_dir()/human_gem_sampling/instances/<version>/
        networks/<network>/S.npz                 scipy CSC, float64, rows x reactions
        networks/<network>/reactions.parquet     one row per column of S, in order: REACTION_COLUMNS
        networks/<network>/rows.parquet          one row per row of S, in order: id, kind ("metabolite" or "total")
        networks/<network>/corrections.parquet   id, reason, source, old_lb, old_ub, new_lb, new_ub
        bounds.safetensors                       "<case>.lb" and "<case>.ub", float64, in the order of reactions.parquet
        cases.parquet                            one row per case: CASE_COLUMNS
        inputs.parquet                           one row per case and measured flux: INPUT_COLUMNS
        INSTANCE.json                            version, SHA-256 of every file above, commit

A run is one sampled case:

    results_dir()/human_gem_sampling/<version>/runs/<run id>/
        fluxes.safetensors   v: draws x reactions that move, float32, without loops; rxn: column of S of each column of v, int32;
                             v_uniform, rxn_uniform: the uniform draws of the reactions that can loop
        summary.parquet      one row per reaction of the network, in order: SUMMARY_COLUMNS
        DONE.json            written last, by pku_wbm.campaign
"""

from __future__ import annotations

import functools
import hashlib
import json
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .paths import PROJECT_ROOT, results_dir

REACTION_COLUMNS = ("id", "name", "equation", "lb_model", "ub_model", "lb", "ub", "added", "exchange")
CASE_COLUMNS = ("case", "network", "condition", "person", "options", "dimension", "closed_by_genes", "blocked")
INPUT_COLUMNS = ("case", "reaction", "mean", "sd", "value", "z", "status")
SUMMARY_COLUMNS = ("id", "mean", "sd", "q05", "q25", "q50", "q75", "q95", "ess", "rhat", "moves", "in_loop")


# ---------------------------------------------------------------- places

def base_dir() -> Path:
    return results_dir() / "human_gem_sampling"


def instance_dir(version: str) -> Path:
    return base_dir() / "instances" / version


def run_dir(version: str, run_id: str) -> Path:
    return base_dir() / version / "runs" / run_id


# ---------------------------------------------------------------- safe writing

def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def fsync_path(path: str | Path) -> None:
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def publish(part: Path, target: Path) -> None:
    """Move a finished file to its final name: on disk first, then the rename, then the folder entry."""
    fsync_path(part)
    os.replace(part, target)
    fsync_path(target.parent)


def write_json(path: Path, obj: Any) -> None:
    part = path.with_name(path.name + ".part")
    part.write_text(json.dumps(obj, indent=1, sort_keys=True, default=_plain) + "\n", encoding="utf-8")
    publish(part, path)


def _plain(x: Any) -> Any:
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (set, frozenset, tuple)):
        return sorted(x) if isinstance(x, (set, frozenset)) else list(x)
    if isinstance(x, Path):
        return str(x)
    raise TypeError(f"{type(x).__name__} does not go into JSON")


def git_commit() -> str:
    """The commit of the working tree; '+' at the end when infant_wbm/src or config has uncommitted changes."""
    git = lambda *a: subprocess.run(["git", "-C", str(PROJECT_ROOT), *a], capture_output=True, text=True).stdout.strip()
    return git("rev-parse", "HEAD") + ("+" if git("status", "--porcelain", "--", "src", "config") else "")


# ---------------------------------------------------------------- instances

@dataclass(frozen=True)
class Network:
    name: str
    S: sp.csc_matrix
    reactions: pd.DataFrame
    rows: pd.DataFrame
    corrections: pd.DataFrame

    @functools.cached_property
    def index(self) -> dict[str, int]:
        return {r: i for i, r in enumerate(self.reactions["id"])}


@dataclass(frozen=True)
class Case:
    """One polytope {v : S v = 0, lb <= v <= ub}, with the names of its reactions."""

    name: str
    network: Network
    lb: np.ndarray
    ub: np.ndarray
    info: dict[str, Any] = field(default_factory=dict)

    @property
    def S(self) -> sp.csc_matrix:
        return self.network.S

    @property
    def ids(self) -> list[str]:
        return self.network.reactions["id"].tolist()


def write_instance(version: str, networks: Mapping[str, Network], bounds: Mapping[str, tuple[np.ndarray, np.ndarray]],
                   cases: pd.DataFrame, inputs: pd.DataFrame, note: str = "", *, replace: bool = False) -> Path:
    """Freeze an instance. An existing version is refused unless replace=True: runs already made point to it."""
    from safetensors.numpy import save_file

    root = instance_dir(version)
    if (root / "INSTANCE.json").exists() and not replace:
        raise FileExistsError(f"instance {version} exists; use another version or replace=True")
    _need(cases, CASE_COLUMNS, "cases")
    _need(inputs, INPUT_COLUMNS, "inputs")
    if set(cases["case"]) != set(bounds) or cases["case"].duplicated().any():
        raise ValueError("cases and bounds do not name the same cases once each")
    root.mkdir(parents=True, exist_ok=True)
    (root / "INSTANCE.json").unlink(missing_ok=True)
    written: list[Path] = []

    def put(rel: str, write) -> None:
        target = root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        part = target.with_name("part-" + target.name)
        write(part)
        publish(part, target)
        written.append(target)

    for name, net in networks.items():
        _need(net.reactions, REACTION_COLUMNS, f"reactions of {name}")
        S = sp.csc_matrix(net.S, dtype=np.float64)
        if S.shape != (len(net.rows), len(net.reactions)) or net.reactions["id"].duplicated().any():
            raise ValueError(f"network {name}: S, rows and reactions do not match")
        put(f"networks/{name}/S.npz", lambda p, S=S: sp.save_npz(p, S))
        for table, frame in (("reactions", net.reactions), ("rows", net.rows), ("corrections", net.corrections)):
            put(f"networks/{name}/{table}.parquet", lambda p, f=frame: f.reset_index(drop=True).to_parquet(p, index=False))
    tensors = {}
    for row in cases.itertuples():
        lb, ub = (np.asarray(x, dtype=np.float64) for x in bounds[row.case])
        n = len(networks[row.network].reactions)
        if lb.shape != (n,) or ub.shape != (n,) or not np.all(lb <= ub):
            raise ValueError(f"case {row.case}: bounds have the wrong length, are not numbers, or cross")
        tensors[f"{row.case}.lb"], tensors[f"{row.case}.ub"] = lb.copy(), ub.copy()
    put("bounds.safetensors", lambda p: save_file(tensors, p))
    put("cases.parquet", lambda p: cases.reset_index(drop=True).to_parquet(p, index=False))
    put("inputs.parquet", lambda p: inputs.reset_index(drop=True).to_parquet(p, index=False))
    write_json(root / "INSTANCE.json", dict(version=version, note=note, commit=git_commit(),
                                            sha256={str(p.relative_to(root)): sha256(p) for p in written}))
    return root


def _need(frame: pd.DataFrame, columns: tuple[str, ...], what: str) -> None:
    if missing := [c for c in columns if c not in frame.columns]:
        raise ValueError(f"{what}: missing columns {missing}")


def instance_sha(version: str) -> str:
    """One hash for the whole instance: that of its list of file hashes."""
    listed = json.loads((instance_dir(version) / "INSTANCE.json").read_text())["sha256"]
    return hashlib.sha256(json.dumps(listed, sort_keys=True).encode()).hexdigest()


@functools.lru_cache(maxsize=4)
def load_network(version: str, name: str) -> Network:
    root = instance_dir(version) / "networks" / name
    table = lambda t: pd.read_parquet(root / f"{t}.parquet")
    return Network(name, sp.csc_matrix(sp.load_npz(root / "S.npz")), table("reactions"), table("rows"), table("corrections"))


def load_cases(version: str) -> pd.DataFrame:
    return pd.read_parquet(instance_dir(version) / "cases.parquet")


def load_inputs(version: str) -> pd.DataFrame:
    return pd.read_parquet(instance_dir(version) / "inputs.parquet")


def load_case(version: str, case: str) -> Case:
    from safetensors import safe_open

    table = load_cases(version).set_index("case")
    if case not in table.index:
        raise KeyError(f"instance {version} has no case {case}")
    info = table.loc[case].to_dict()
    with safe_open(instance_dir(version) / "bounds.safetensors", framework="numpy") as f:
        lb, ub = f.get_tensor(f"{case}.lb"), f.get_tensor(f"{case}.ub")
    return Case(case, load_network(version, info["network"]), lb, ub, info)


# ---------------------------------------------------------------- runs

def write_run(out_dir: Path, v: np.ndarray, rxn: np.ndarray, v_uniform: np.ndarray, rxn_uniform: np.ndarray,
              summary: pd.DataFrame, meta: Mapping[str, Any] | None = None) -> list[str]:
    """Write a run into out_dir (draws x reactions) and return the names of its files.

    meta goes into the header as one JSON text: safetensors writes several keys in random order, which would change the SHA-256."""
    from safetensors.numpy import save_file

    _need(summary, SUMMARY_COLUMNS, "summary")
    tensors = {}
    for key, values, columns in (("v", v, rxn), ("v_uniform", v_uniform, rxn_uniform)):
        values, columns = np.ascontiguousarray(values, dtype=np.float32), np.ascontiguousarray(columns, dtype=np.int32)
        if values.ndim != 2 or values.shape[1] != len(columns) or not np.isfinite(values).all():
            raise ValueError(f"{key}: must be draws x reactions, finite, with one column number each")
        tensors[key], tensors["rxn" + key[1:]] = values, columns
    save_file(tensors, out_dir / "fluxes.safetensors", metadata={"meta": json.dumps(dict(meta or {}), sort_keys=True, default=_plain)})
    summary.reset_index(drop=True).to_parquet(out_dir / "summary.parquet", index=False)
    return ["fluxes.safetensors", "summary.parquet"]


def read_run(path: Path, *, dense: int | None = None) -> dict[str, np.ndarray]:
    """The arrays of a run. dense=n returns v as draws x n reactions, with zeros where nothing moves."""
    from safetensors.numpy import load_file

    out = load_file(path / "fluxes.safetensors")
    if dense is not None:
        full = np.zeros((out["v"].shape[0], dense), dtype=np.float32)
        full[:, out["rxn"]] = out["v"]
        out["v"], out["rxn"] = full, np.arange(dense, dtype=np.int32)
    return out
