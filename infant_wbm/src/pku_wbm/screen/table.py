"""Sharded, resumable evaluation of perturbation "conditions" on marker objectives.

A condition closes a reaction set (v_R = 0) and/or forces one (s * sum_{r in F} v_r >= rhs). For each marker
objective it records the maximal value. The defect atlas (healthy arm = forcing, defect arm = closure), the
mid-training perturbations and the explanation ground truth all go through ``run_conditions``.

Speed: marker-outer, condition-inner (measured 1.4x faster than the reverse), one HiGHS session per task with helper
columns only for the task's forced sets. Exact certificates skip LPs: a wild-type optimum with v_R = 0 is optimal for
the closure, and one meeting the forcing is optimal for the forced LP.

Provenance codes per value: 0 not requested, 1 solved, 2 certified, 3 solved after a cold retry, 4 infeasible,
5 unbounded, 6 failed.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from . import protocol as P

NOT_REQUESTED, SOLVED, CERTIFIED, COLD, INFEASIBLE, UNBOUNDED, FAILED = range(7)
CERT_TOL = 1e-9


@dataclass(frozen=True)
class Condition:
    closed: tuple[int, ...] = ()
    forced: tuple[int, ...] = ()
    s: float = 1.0
    rhs: float = 0.0
    markers: tuple[int, ...] | None = None  # objective reactions to evaluate; None = every task marker


def _objective_sign(net: P.Network, j: int) -> float:
    return net.secretion_sign(j) if int(j) in net.ex_pos else 1.0


def _task_worker(task: tuple[int, list[tuple[int, Condition]], list[int]]) -> dict[str, Any]:
    tid, conds, markers = task
    net, lb, ub = P._CTX["net"], P._CTX["lb"], P._CTX["ub"]
    forced = [(i, c) for i, (_, c) in enumerate(conds) if c.forced]
    helper_of = {i: k for k, (i, _) in enumerate(forced)}
    sess = P.Session(net.S, lb, ub, groups=[(np.array(c.forced, int), c.s) for _, c in forced])
    nm = len(markers)
    val = np.full((len(conds), nm), np.nan)
    prov = np.zeros((len(conds), nm), np.int8)
    anchors = np.full(nm, np.nan)
    want = [set(markers) if c.markers is None else set(c.markers) for _, c in conds]
    t0 = time.perf_counter()
    for a, j in enumerate(markers):
        users = [i for i in range(len(conds)) if j in want[i]]
        if not users:
            continue
        sess.set_cost(j, _objective_sign(net, j))
        st, w = sess.solve()
        anchors[a] = w
        v = sess.x() if st == "optimal" else None
        for i in users:
            c = conds[i][1]
            if c.closed and P.closure_conflict(lb, ub, c.closed):
                prov[i, a] = INFEASIBLE
                continue
            if v is not None and _certified(c, v):
                val[i, a], prov[i, a] = w, CERTIFIED
                continue
            touched = list(c.closed)
            for r in c.closed:
                sess.set_bounds(r, 0.0, 0.0)
            if c.forced:
                sess.set_bounds(sess.helper(helper_of[i]), c.rhs, P.INF)
            n0 = sess.n_solves
            st, x = sess.solve()
            sess.restore(touched)
            if c.forced:
                sess.set_bounds(sess.helper(helper_of[i]), -P.INF, P.INF)
            val[i, a] = x
            prov[i, a] = {"optimal": SOLVED if sess.n_solves - n0 == 1 else COLD, "infeasible": INFEASIBLE,
                          "unbounded": UNBOUNDED}.get(st, FAILED)
        sess.set_cost(j, 0.0)
    return {"task": tid, "cond_ids": np.array([cid for cid, _ in conds], np.int64), "markers": np.array(markers),
            "values": val, "prov": prov, "anchors": anchors, "seconds": time.perf_counter() - t0,
            "lp_seconds": sess.seconds, "n_solves": sess.n_solves}


def _certified(c: Condition, v: np.ndarray) -> bool:
    if c.closed and c.forced:
        return False
    if c.closed:
        return bool(np.all(np.abs(v[list(c.closed)]) <= CERT_TOL))
    if c.forced:
        return bool(c.s * v[list(c.forced)].sum() >= c.rhs - CERT_TOL)
    return True  # the unperturbed network: the anchor is the answer


def run_conditions(net: P.Network, lb: np.ndarray, ub: np.ndarray, conditions: Sequence[Condition],
                   markers: Sequence[int], shard_dir: str | Path, task_size: int = 16, nproc: int = 12,
                   time_cap: float | None = None, log=None, order: Sequence[int] | None = None) -> dict[str, Any]:
    """Evaluate every condition on its markers; resumable through one .npz shard per task.

    order: optional priority order of condition indices (tasks are cut along it, so a time cap keeps a prefix).
    Returns arrays over (condition, marker): values, prov, plus per-task timing and the completed-condition mask."""
    shard_dir = Path(shard_dir)
    shard_dir.mkdir(parents=True, exist_ok=True)
    markers = [int(j) for j in markers]
    idx = list(range(len(conditions))) if order is None else [int(i) for i in order]
    tasks = []
    for t, start in enumerate(range(0, len(idx), task_size)):
        ids = idx[start:start + task_size]
        conds = [(i, conditions[i]) for i in ids]
        need = sorted(set().union(*[set(markers) if c.markers is None else set(c.markers) for _, c in conds]))
        tasks.append((t, conds, need))
    todo = [t for t in tasks if not (shard_dir / f"task_{t[0]:05d}.npz").exists()]
    P._CTX.clear()
    P._CTX.update(net=net, lb=lb, ub=ub)
    t_start = time.time()
    done = len(tasks) - len(todo)
    _log(log, f"{len(tasks)} tasks ({len(conditions)} conditions x {len(markers)} markers); {done} already on disk")

    def save(res: dict[str, Any]) -> None:
        tmp = shard_dir / f"task_{res['task']:05d}.tmp.npz"
        np.savez(tmp, **{k: v for k, v in res.items()})
        tmp.rename(shard_dir / f"task_{res['task']:05d}.npz")

    if nproc <= 1:
        for task in todo:
            if time_cap and time.time() - t_start > time_cap:
                break
            save(_task_worker(task))
    elif todo:
        with ProcessPoolExecutor(nproc, mp_context=mp.get_context("fork")) as pool:
            pending, queue = set(), list(todo)
            while queue or pending:
                while queue and len(pending) < 2 * nproc and not (time_cap and time.time() - t_start > time_cap):
                    pending.add(pool.submit(_task_worker, queue.pop(0)))
                if not pending:
                    break
                finished, pending = wait(pending, return_when=FIRST_COMPLETED)
                for f in finished:
                    save(f.result())
                    done += 1
                el = time.time() - t_start
                left = len(tasks) - done
                _log(log, f"task {done}/{len(tasks)}  {el/60:.1f} min  eta {el / max(done - (len(tasks) - len(todo)), 1) * left / 60:.1f} min")
                if time_cap and el > time_cap and queue:
                    _log(log, f"time cap reached: {len(queue)} tasks not started")
                    queue.clear()
    return merge_shards(shard_dir, len(conditions), markers)


def merge_shards(shard_dir: str | Path, n_conditions: int, markers: Sequence[int]) -> dict[str, Any]:
    pos = {int(j): a for a, j in enumerate(markers)}
    val = np.full((n_conditions, len(markers)), np.nan)
    prov = np.zeros((n_conditions, len(markers)), np.int8)
    have = np.zeros(n_conditions, bool)
    secs = lp_secs = 0.0
    solves = 0
    anchors: dict[int, list[float]] = {}
    for f in sorted(Path(shard_dir).glob("task_*.npz")):
        if f.name.endswith(".tmp.npz"):
            continue
        d = np.load(f)
        cols = np.array([pos[int(j)] for j in d["markers"]], int)
        rows = d["cond_ids"]
        val[np.ix_(rows, cols)] = np.where(d["prov"] > 0, d["values"], val[np.ix_(rows, cols)])
        prov[np.ix_(rows, cols)] = np.maximum(prov[np.ix_(rows, cols)], d["prov"])
        have[rows] = True
        secs += float(d["seconds"])
        lp_secs += float(d["lp_seconds"])
        solves += int(d["n_solves"])
        for j, a in zip(d["markers"], d["anchors"]):
            if np.isfinite(a):
                anchors.setdefault(int(j), []).append(float(a))
    return {"values": val, "prov": prov, "done": have, "cpu_seconds": secs, "lp_seconds": lp_secs,
            "n_solves": solves, "anchors": anchors}


def _log(log, msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    if log is None:
        print(line, flush=True)
    else:
        with open(log, "a") as fh:
            fh.write(line + "\n")


# ---------------------------------------------------------------- the defect atlas

def atlas_conditions(defects: Sequence[P.Defect], frac: float = 0.75) -> list[Condition]:
    """Two conditions per defect, in order: healthy arm (forced), defect arm (closed)."""
    out = []
    for d in defects:
        out.append(Condition(forced=d.rxns, s=d.s, rhs=frac * d.z))
        out.append(Condition(closed=d.rxns))
    return out


def atlas_arrays(res: dict[str, Any], n_defects: int) -> dict[str, np.ndarray]:
    v, p = res["values"], res["prov"]
    return {"H": v[0::2], "D": v[1::2], "prov_H": p[0::2], "prov_D": p[1::2],
            "done": res["done"][0::2] & res["done"][1::2]}


def save_json(path: str | Path, obj: Any) -> None:
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        if hasattr(o, "__dataclass_fields__"):
            return asdict(o)
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(obj, indent=1, default=conv))
