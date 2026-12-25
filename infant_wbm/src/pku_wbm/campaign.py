"""Runs units of work so that a crash, a reboot or a killed worker loses at most the unit in hand.

    python -m pku_wbm.campaign work --kind sampling --threads 3 [--only ID ...]   # until nothing is left; several may run at once
    python -m pku_wbm.campaign status [--write]                                   # --write renews runs.csv and the table in PROGRESS.md
    python -m pku_wbm.campaign verify [--kind K]                                  # computes the SHA-256 of every output again
    python -m pku_wbm.campaign retry ID                                           # forget the failures of a unit
    python -m pku_wbm.campaign list --kind K

A unit has a folder. In it:

    .lock            held with flock while a worker has the unit; never deleted. The system frees it when the worker dies.
    attempts.json    counted before the work starts, so a killed worker counts too. After 3 the unit is marked as failed.
    part/            where the unit writes; emptied only by the worker that holds the lock
    <outputs>        moved here, one by one, once they are on disk
    DONE.json        written last: parameters, seed, SHA-256 of the outputs, of the instance and of the code, checks, seconds
    FAILED.json      written instead when a check does not pass or the attempts run out

A unit is skipped when its DONE.json has the same parameters, instance and code; otherwise it is made again.
The configuration is config/human_gem_campaign.yaml. Everything is under results_dir()/human_gem_sampling.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import fcntl
import fnmatch
import hashlib
import importlib
import itertools
import json
import os
import re
import shutil
import sys
import time
import traceback
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator

import yaml

from . import campaign_io as io
from .paths import CONFIG_DIR, PROJECT_ROOT

CONFIG = CONFIG_DIR / "human_gem_campaign.yaml"
PLAN = PROJECT_ROOT / "docs" / "plans" / "2026-12-25-human-gem-sampling"
MAX_ATTEMPTS = 3
RELAUNCH = 75  # exit code of a worker whose code changed under it: scripts/worker.sh starts it again
RUN_FIELDS = ("id", "group", "instance", "case", "seed", "draws", "state", "attempts", "dimension", "ess_min", "rhat_max",
              "balance", "failed", "seconds", "code", "commit", "sha256")


class CheckFailed(Exception):
    """A unit finished but one of its checks did not pass. It is not tried again: the same input gives the same answer."""

    def __init__(self, failed: Iterable[str], checks: dict[str, Any] | None = None):
        self.failed, self.checks = list(failed), dict(checks or {})
        super().__init__("checks that did not pass: " + ", ".join(self.failed))


@dataclass(frozen=True)
class Unit:
    id: str
    kind: str
    folder: Path
    params: dict[str, Any]
    group: str = ""


@dataclass(frozen=True)
class Kind:
    name: str
    function: str
    folder: str
    code: tuple[str, ...]


# ---------------------------------------------------------------- what there is to do

def load_config(path: str | Path = CONFIG) -> dict[str, Any]:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def kinds(cfg: dict[str, Any]) -> dict[str, Kind]:
    return {n: Kind(n, k["function"], k["folder"], tuple(k["code"])) for n, k in cfg["kinds"].items()}


def expand(pattern: str) -> list[str]:
    """'p{00..19}_{healthy,pku}' as in bash: every combination, the first brace slowest."""
    parts = re.split(r"\{([^{}]*)\}", pattern)
    options = []
    for i, text in enumerate(parts):
        if i % 2 == 0:
            options.append([text])
        elif span := re.fullmatch(r"(\d+)\.\.(\d+)", text):
            a, b = span.groups()
            options.append([str(k).zfill(len(a)) for k in range(int(a), int(b) + 1)])
        else:
            options.append(text.split(","))
    return ["".join(x) for x in itertools.product(*options)]


def sampling_units(cfg: dict[str, Any], kind: Kind, instance: str | None = None) -> list[Unit]:
    spec = cfg["sampling"]
    version = instance or spec["instance"]
    known = sorted(io.load_cases(version)["case"])
    out = []
    for group, g in spec["groups"].items():
        cases = g["cases"] if isinstance(g["cases"], list) else expand(g["cases"])
        for name in cases:
            for case in (fnmatch.filter(known, name) if "*" in name else [name] if name in known else []):
                for seed in g["seeds"]:
                    params = dict(instance=version, case=case, seed=seed, draws=spec["draws"], **(g.get("options") or {}).get(case, {}))
                    run = f"{case}_s{seed}"
                    out.append(Unit(run, kind.name, io.base_dir() / kind.folder.format(instance=version) / run, params, group))
    return out


def block_units(cfg: dict[str, Any], kind: Kind) -> list[Unit]:
    total, size = cfg[kind.name]["total"], cfg[kind.name]["block"]
    return [Unit(f"{kind.name}_{a:05d}", kind.name, io.base_dir() / kind.folder / f"{a:05d}", dict(first=a, last=min(a + size, total)))
            for a in range(0, total, size)]


def units(cfg: dict[str, Any], name: str, instance: str | None = None) -> list[Unit]:
    kind = kinds(cfg)[name]
    if "units" in cfg.get(name, {}):  # an explicit list, as the tests use
        return [Unit(u["id"], name, io.base_dir() / kind.folder / u["id"], u.get("params", {})) for u in cfg[name]["units"]]
    return sampling_units(cfg, kind, instance) if name == "sampling" else block_units(cfg, kind)


# ---------------------------------------------------------------- what a finished unit depends on

def code_sha(kind: Kind) -> str:
    """One hash for the source files of a kind: names and contents, in a fixed order."""
    files: list[Path] = []
    for rel in kind.code:
        p = PROJECT_ROOT / rel
        files += sorted(q for q in p.rglob("*") if q.suffix in {".py", ".cpp"} and "__pycache__" not in q.parts) if p.is_dir() else [p]
    h = hashlib.sha256()
    for f in files:
        h.update(str(f.relative_to(PROJECT_ROOT)).encode() + b"\0" + f.read_bytes() + b"\0")
    return h.hexdigest()


def stamp(unit: Unit, code: str) -> dict[str, Any]:
    return dict(params=unit.params, code_sha=code,
                instance_sha=io.instance_sha(unit.params["instance"]) if "instance" in unit.params else None)


def read_json(path: Path) -> dict[str, Any] | None:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def is_done(unit: Unit, want: dict[str, Any]) -> bool:
    done = read_json(unit.folder / "DONE.json")
    return done is not None and all(done.get(k) == v for k, v in json.loads(json.dumps(want)).items())


def has_failed(unit: Unit, want: dict[str, Any]) -> bool:
    failed = read_json(unit.folder / "FAILED.json")
    return failed is not None and all(failed.get(k) == v for k, v in json.loads(json.dumps(want)).items())


# ---------------------------------------------------------------- one unit

@contextlib.contextmanager
def reserve(unit: Unit) -> Iterator[bool]:
    """True while this process holds the unit. Child processes started with exec do not inherit the lock."""
    unit.folder.mkdir(parents=True, exist_ok=True)
    fd = os.open(unit.folder / ".lock", os.O_RDWR | os.O_CREAT | os.O_CLOEXEC, 0o644)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
            return
        yield True
    finally:
        os.close(fd)


def resolve(function: str) -> Callable[..., dict[str, Any]]:
    module, name = function.split(":")
    return getattr(importlib.import_module(module), name)


def make(unit: Unit, kind: Kind, want: dict[str, Any], threads: int) -> str:
    """Make a reserved unit. Returns 'done', 'failed' or 'error' (an error that may be tried again)."""
    folder, part = unit.folder, unit.folder / "part"
    attempts = read_json(folder / "attempts.json") or {}
    if any(attempts.get(k) != v for k, v in json.loads(json.dumps(want)).items()):
        attempts = {**want, "count": 0, "errors": []}  # other parameters, instance or code: count from zero
    if attempts["count"] >= MAX_ATTEMPTS:
        io.write_json(folder / "FAILED.json", {**want, "id": unit.id, "failed": ["attempts"], "attempts": attempts})
        return "failed"
    for name in ("DONE.json", "FAILED.json"):  # stale: the outputs are about to change
        (folder / name).unlink(missing_ok=True)
    attempts["count"] += 1
    io.write_json(folder / "attempts.json", attempts)
    shutil.rmtree(part, ignore_errors=True)
    part.mkdir()
    start = time.time()
    try:
        result = resolve(kind.function)(dict(unit.params), part, threads=threads)
        files = list(result["files"])
        if left := sorted({p.name for p in part.iterdir()} ^ set(files)):
            raise RuntimeError(f"files written and files listed differ: {left}")
    except CheckFailed as e:
        shutil.rmtree(part, ignore_errors=True)
        io.write_json(folder / "FAILED.json", {**want, "id": unit.id, "failed": e.failed, "checks": e.checks, "commit": io.git_commit()})
        return "failed"
    except Exception:
        attempts["errors"].append(traceback.format_exc(limit=8)[-3000:])
        io.write_json(folder / "attempts.json", attempts)
        return "error"
    for old in folder.iterdir():  # outputs of an earlier version that this one does not write
        if old.is_file() and not old.name.startswith(".") and old.name not in files and old.name != "attempts.json":
            old.unlink()
    sums = {}
    for name in files:
        sums[name] = io.sha256(part / name)
        io.publish(part / name, folder / name)
    part.rmdir()
    io.write_json(folder / "DONE.json", {**want, "id": unit.id, "kind": unit.kind, "group": unit.group, "sha256": sums,
                                         "checks": result.get("checks", {}), "commit": io.git_commit(), "attempts": attempts["count"],
                                         "threads": threads, "seconds": round(time.time() - start, 1),
                                         "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    return "done"


def work(cfg: dict[str, Any], name: str, threads: int, only: Iterable[str] = (), instance: str | None = None,
         log: Callable[[str], None] = print) -> int:
    """Make the units of a kind, or only those named, until none is left for this worker."""
    only = set(only)
    every = [u for u in units(cfg, name, instance) if not only or u.id in only]
    if only - {u.id for u in every}:
        raise SystemExit(f"unknown units: {sorted(only - {u.id for u in every})}")
    return work_on(every, kinds(cfg)[name], threads, log)


def work_on(every: list[Unit], kind: Kind, threads: int, log: Callable[[str], None] = print) -> int:
    """Make these units until none is left. Units held by other workers are left to them.

    The hash of the code is taken once, before the code is imported. If the files change later, the worker stops with RELAUNCH
    instead of signing old results with the new hash."""
    code = code_sha(kind)
    while True:
        moved = False
        for unit in every:
            want = stamp(unit, code)
            if is_done(unit, want) or has_failed(unit, want):
                continue
            if code_sha(kind) != code:
                log("the code changed: this worker stops, to start again with the new code")
                return RELAUNCH
            with reserve(unit) as mine:
                if not mine or is_done(unit, want) or has_failed(unit, want):
                    continue
                moved = True
                log(f"{time.strftime('%H:%M:%S')} {unit.id} starts")
                state = make(unit, kind, want, threads)
                note = ""
                if state != "done":
                    found = read_json(unit.folder / ("FAILED.json" if state == "failed" else "attempts.json")) or {}
                    note = f": {found.get('failed') or found.get('errors', [''])[-1].strip().splitlines()[-1]}"
                log(f"{time.strftime('%H:%M:%S')} {unit.id} {state}{note}")
        if not moved:
            return 0


# ---------------------------------------------------------------- state of the campaign

def state_of(unit: Unit, want: dict[str, Any]) -> str:
    if is_done(unit, want):
        return "done"
    if has_failed(unit, want):
        return "failed"
    if (unit.folder / ".lock").exists():
        with reserve(unit) as mine:
            if not mine:
                return "running"
    return "stale" if (unit.folder / "DONE.json").exists() else "to do"


def rows(cfg: dict[str, Any], name: str = "sampling", instance: str | None = None) -> list[dict[str, Any]]:
    code, out = code_sha(kinds(cfg)[name]), []
    for unit in units(cfg, name, instance):
        want = stamp(unit, code)
        state = state_of(unit, want)
        found = (read_json(unit.folder / ("DONE.json" if state == "done" else "FAILED.json")) or {}) if state in ("done", "failed") else {}
        checks, count = found.get("checks", {}), (read_json(unit.folder / "attempts.json") or {}).get("count", 0)
        out.append(dict(id=unit.id, group=unit.group, instance=unit.params.get("instance", ""), case=unit.params.get("case", ""),
                        seed=unit.params.get("seed", ""), draws=unit.params.get("draws", ""), state=state, attempts=count,
                        dimension=checks.get("dimension", ""), ess_min=checks.get("ess_min", ""), rhat_max=checks.get("rhat_max", ""),
                        balance=checks.get("balance", ""), failed=" ".join(found.get("failed", [])), seconds=found.get("seconds", ""),
                        code=found.get("code_sha", "")[:12], commit=found.get("commit", "")[:12],
                        sha256=found.get("sha256", {}).get("fluxes.safetensors", "")))
    return out


def progress_table(table: list[dict[str, Any]]) -> str:
    states = ("done", "running", "failed", "stale", "to do")
    lines = ["| Group | " + " | ".join(states) + " |", "|---|" + "---|" * len(states)]
    for group in dict.fromkeys(r["group"] for r in table):
        n = Counter(r["state"] for r in table if r["group"] == group)
        lines.append(f"| {group} | " + " | ".join(str(n[s]) for s in states) + " |")
    if failed := [f"`{r['id']}` ({r['failed']})" for r in table if r["state"] == "failed"]:
        lines += ["", "Failed: " + ", ".join(failed) + "."]
    return "\n".join(lines)


def write_status(table: list[dict[str, Any]], plan: Path = PLAN) -> None:
    part = plan / "runs.csv.part"
    with part.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=RUN_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    io.publish(part, plan / "runs.csv")
    path = plan / "PROGRESS.md"
    text = path.read_text(encoding="utf-8")
    head = "\n## Runs\n"
    if text.count(head) != 1:
        raise ValueError(f"{path}: expected one '## Runs' section")
    before, after = text.split(head)
    rest = re.search(r"\n## ", after)
    part = plan / "PROGRESS.md.part"
    part.write_text(before + head + "\n" + progress_table(table) + "\n" + (after[rest.start():] if rest else ""), encoding="utf-8")
    io.publish(part, path)


def verify(cfg: dict[str, Any], names: Iterable[str], instance: str | None = None) -> int:
    """Number of finished units whose files are missing or have changed."""
    bad = n = 0
    for name in names:
        for unit in units(cfg, name, instance):
            if (done := read_json(unit.folder / "DONE.json")) is None:
                continue
            n += 1
            wrong = [f for f, s in done["sha256"].items() if not (unit.folder / f).exists() or io.sha256(unit.folder / f) != s]
            if wrong:
                bad += 1
                print(f"{unit.id}: {wrong}")
    print(f"{n} finished units checked, {bad} with missing or changed files")
    return bad


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=str(CONFIG))
    ap.add_argument("--instance", help="use this instance instead of the one in the configuration")
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("work")
    p.add_argument("--kind", required=True)
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--only", nargs="+", default=[])
    p = sub.add_parser("status")
    p.add_argument("--write", action="store_true")
    p = sub.add_parser("verify")
    p.add_argument("--kind")
    p = sub.add_parser("retry")
    p.add_argument("id")
    p = sub.add_parser("list")
    p.add_argument("--kind", required=True)
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    every = [k for k in kinds(cfg) if k in cfg]
    if a.command == "work":
        return work(cfg, a.kind, a.threads, a.only, a.instance, log=lambda s: print(s, flush=True))
    if a.command == "list":
        print("\n".join(u.id for u in units(cfg, a.kind, a.instance)))
        return 0
    if a.command == "verify":
        return 1 if verify(cfg, [a.kind] if a.kind else every, a.instance) else 0
    if a.command == "status":
        for name in every:
            try:
                table = rows(cfg, name, a.instance)
            except FileNotFoundError as e:
                print(f"{name}: no units yet ({e})")
                continue
            print(f"{name}: " + ", ".join(f"{n} {s}" for s, n in Counter(r["state"] for r in table).items()))
            if a.write and name == "sampling":
                write_status(table)
        return 0
    found = [u for name in every for u in units(cfg, name, a.instance) if u.id == a.id]
    if not found:
        raise SystemExit(f"unknown unit {a.id}")
    with reserve(found[0]) as mine:
        if not mine:
            raise SystemExit(f"{a.id} is running")
        for name in ("FAILED.json", "attempts.json"):
            (found[0].folder / name).unlink(missing_ok=True)
    return 0


if __name__ == "__main__":  # run the imported module: units raise its CheckFailed, not the one of __main__
    from pku_wbm import campaign

    sys.exit(campaign.main())
