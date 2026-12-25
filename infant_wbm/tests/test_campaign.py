"""The campaign runner: a killed worker loses only its unit, versions are never mixed, failures are recorded."""

import hashlib
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest
import yaml

from pku_wbm import campaign as C
from pku_wbm import campaign_io as io

ROOT = Path(__file__).resolve().parents[1]
TOY = '''
import hashlib, os, pathlib, time
from pku_wbm.campaign import CheckFailed

def run_unit(params, out_dir, threads=3):
    if params.get("raise"):
        raise RuntimeError("broken on purpose")
    data = b"".join(hashlib.sha256(f"{params['seed']} {i}".encode()).digest() for i in range(2000))
    with open(out_dir / "a.bin", "wb") as fh:
        fh.write(data[:1000]); fh.flush()
        flag = pathlib.Path(os.environ["TOY_DIR"]) / f"slow_{params['seed']}"
        (pathlib.Path(os.environ["TOY_DIR"]) / f"started_{params['seed']}").write_text(str(threads))
        while flag.exists():
            time.sleep(0.02)
        fh.write(data[1000:])
    if params.get("fail"):
        raise CheckFailed(["rhat"], {"rhat_max": 1.2})
    return {"files": ["a.bin"], "checks": {"dimension": 3}}
'''


@pytest.fixture
def toy(tmp_path, monkeypatch):
    (tmp_path / "toy_units.py").write_text(TOY)
    cfg = {"kinds": {"toy": {"function": "toy_units:run_unit", "python": ".venv/bin/python", "folder": "toy", "code": [str(tmp_path / "toy_units.py")]}},
           "toy": {"units": [{"id": f"u{i}", "params": {"seed": i}} for i in range(4)]}}
    path = tmp_path / "campaign.yaml"
    path.write_text(yaml.safe_dump(cfg))
    monkeypatch.setenv("PKU_WBM_DATA", str(tmp_path / "data"))
    monkeypatch.setenv("TOY_DIR", str(tmp_path))
    monkeypatch.setenv("PYTHONPATH", f"{tmp_path}{os.pathsep}{ROOT / 'src'}")
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setattr(C, "PROJECT_ROOT", Path("/"))  # the toy code lives outside the project
    sys.modules.pop("toy_units", None)
    return tmp_path, cfg, path


def folder(i):
    return io.base_dir() / "toy" / f"u{i}"


def start(path, *extra):
    code = "import sys, pathlib; from pku_wbm import campaign as C; C.PROJECT_ROOT = pathlib.Path('/'); sys.exit(C.main(sys.argv[1:]))"
    return subprocess.Popen([sys.executable, "-c", code, "--config", str(path), "work", "--kind", "toy", *extra], stdout=subprocess.PIPE, text=True)


def wait_for(path, seconds=20):
    end = time.time() + seconds
    while not path.exists():
        assert time.time() < end, f"{path.name} did not appear"
        time.sleep(0.02)


def expected(seed):
    return hashlib.sha256(b"".join(hashlib.sha256(f"{seed} {i}".encode()).digest() for i in range(2000))).hexdigest()


def test_kill_loses_only_the_unit_in_hand(toy):
    tmp, cfg, path = toy
    (tmp / "slow_2").touch()
    worker = start(path)
    wait_for(tmp / "started_2")
    before = {i: (folder(i) / "DONE.json").stat().st_mtime_ns for i in (0, 1)}
    assert (folder(2) / "part" / "a.bin").stat().st_size == 1000 and not (folder(2) / "a.bin").exists()
    worker.send_signal(signal.SIGKILL)
    worker.wait()
    (tmp / "slow_2").unlink()
    again = start(path)
    out = again.communicate(timeout=30)[0]
    assert again.returncode == 0
    assert [line.split()[1] for line in out.splitlines() if line.endswith("starts")] == ["u2", "u3"]
    assert {i: (folder(i) / "DONE.json").stat().st_mtime_ns for i in (0, 1)} == before
    for i in range(4):
        done = json.loads((folder(i) / "DONE.json").read_text())
        assert done["sha256"]["a.bin"] == expected(i) == io.sha256(folder(i) / "a.bin")
        assert done["attempts"] == (2 if i == 2 else 1)
        assert not (folder(i) / "part").exists() and (folder(i) / ".lock").exists()


def test_two_workers_share_the_units(toy):
    tmp, cfg, path = toy
    for i in range(4):
        (tmp / f"slow_{i}").touch()
    first = start(path)
    wait_for(tmp / "started_0")
    second = start(path)
    wait_for(tmp / "started_1")
    assert C.state_of(C.units(cfg, "toy")[0], C.stamp(C.units(cfg, "toy")[0], C.code_sha(C.kinds(cfg)["toy"]))) == "running"
    for i in range(4):
        (tmp / f"slow_{i}").unlink()
    out = first.communicate(timeout=30)[0] + second.communicate(timeout=30)[0]
    assert sorted(line.split()[1] for line in out.splitlines() if line.endswith("starts")) == ["u0", "u1", "u2", "u3"]


def test_errors_are_tried_three_times_and_checks_once(toy):
    tmp, cfg, path = toy
    cfg["toy"]["units"] = [{"id": "u0", "params": {"seed": 0, "raise": True}}, {"id": "u1", "params": {"seed": 1, "fail": True}},
                           {"id": "u2", "params": {"seed": 2}}]
    log = []
    assert C.work(cfg, "toy", 3, log=log.append) == 0
    failed = [json.loads((folder(i) / "FAILED.json").read_text()) for i in (0, 1)]
    assert failed[0]["failed"] == ["attempts"] and failed[0]["attempts"]["count"] == 3
    assert "broken on purpose" in failed[0]["attempts"]["errors"][0]
    assert failed[1]["failed"] == ["rhat"] and failed[1]["checks"]["rhat_max"] == 1.2
    assert not (folder(1) / "a.bin").exists() and (folder(2) / "DONE.json").exists()
    assert [r["state"] for r in C.rows(cfg, "toy")] == ["failed", "failed", "done"]
    assert C.work(cfg, "toy", 3, log=log.append) == 0 and len(log) == 12  # nothing new was started: 4 + 1 + 1 tries, two lines each


def test_a_failed_check_is_final_with_python_m(toy, tmp_path):
    """`python -m pku_wbm.campaign` holds the module twice; the exception of a unit must still be recognised."""
    _, cfg, path = toy
    cfg["toy"]["units"] = [{"id": "u0", "params": {"seed": 0, "fail": True}}]
    cfg["kinds"]["toy"]["code"] = [os.path.relpath(tmp_path / "toy_units.py", ROOT)]
    path.write_text(yaml.safe_dump(cfg))
    r = subprocess.run([sys.executable, "-m", "pku_wbm.campaign", "--config", str(path), "work", "--kind", "toy"], capture_output=True, text=True)
    found = json.loads((folder(0) / "FAILED.json").read_text())
    assert found["failed"] == ["rhat"] and found["checks"] == {"rhat_max": 1.2}, r.stdout + r.stderr
    assert json.loads((folder(0) / "attempts.json").read_text())["count"] == 1


def test_changes_make_a_unit_stale(toy):
    tmp, cfg, path = toy
    assert C.work(cfg, "toy", 3, log=lambda s: None) == 0
    first = (folder(0) / "DONE.json").read_text()
    cfg["toy"]["units"][0]["params"]["extra"] = 1.5
    assert [r["state"] for r in C.rows(cfg, "toy")] == ["stale", "done", "done", "done"]
    (tmp / "toy_units.py").write_text(TOY + "# edited\n")
    assert {r["state"] for r in C.rows(cfg, "toy")} == {"stale"}
    started = []
    assert C.work(cfg, "toy", 3, log=started.append) == 0
    assert sum(s.endswith("starts") for s in started) == 4 and (folder(0) / "DONE.json").read_text() != first


def test_worker_stops_when_its_code_changes(toy):
    tmp, cfg, path = toy
    def edit(line):
        if line.endswith("u1 done"):
            (tmp / "toy_units.py").write_text(TOY + "# edited while running\n")
    assert C.work(cfg, "toy", 3, log=edit) == C.RELAUNCH
    assert not (folder(2) / "DONE.json").exists()


def test_verify_finds_a_changed_file(toy, capsys):
    tmp, cfg, path = toy
    C.work(cfg, "toy", 3, log=lambda s: None)
    assert C.verify(cfg, ["toy"]) == 0
    with open(folder(3) / "a.bin", "r+b") as fh:
        fh.write(b"x")
    assert C.verify(cfg, ["toy"]) == 1 and "u3" in capsys.readouterr().out


def test_status_rewrites_only_its_section(toy, tmp_path):
    _, cfg, _ = toy
    C.work(cfg, "toy", 3, log=lambda s: None)
    (tmp_path / "PROGRESS.md").write_text("# Progress\n\ntext\n\n## Runs\n\nold\n\n## After\n\nkept\n")
    C.write_status(C.rows(cfg, "toy"), tmp_path)
    text = (tmp_path / "PROGRESS.md").read_text()
    assert "old" not in text and text.startswith("# Progress\n\ntext\n\n## Runs\n") and text.endswith("\n## After\n\nkept\n")
    assert (tmp_path / "runs.csv").read_text().count("\n") == 5


def test_names_of_the_cases():
    assert C.expand("p{00..19}_{healthy,pku}")[:3] == ["p00_healthy", "p00_pku", "p01_healthy"]
    assert len(C.expand("p{00..19}_{healthy,pku}")) == 40 and C.expand("plain") == ["plain"]


def test_worker_script_starts_a_dead_worker_again(tmp_path):
    root = tmp_path / "project"
    for d in ("scripts", "config", ".venv/bin", "src"):
        (root / d).mkdir(parents=True)
    (root / "scripts/worker.sh").write_bytes((ROOT / "scripts/worker.sh").read_bytes())
    (root / "config/human_gem_campaign.yaml").write_text("kinds: {toy: {python: ./fake}}\n")
    (root / ".venv/bin/python").write_text(f'#!/bin/bash\nexec "{sys.executable}" "$@"\n')
    (root / ".venv/bin/python").chmod(0o755)
    (root / "fake").write_text('#!/bin/bash\nn=$(cat n 2>/dev/null || echo 0); echo $((n+1)) > n\necho "$*|$OMP_NUM_THREADS $NUMBA_NUM_THREADS" >> calls\n(( n == 0 )) && kill -9 $$\n(( n == 1 )) && exit 75\nexit 0\n')
    (root / "fake").chmod(0o755)
    r = subprocess.run(["bash", "scripts/worker.sh", "toy", "2", "--only", "u1"], cwd=root, env={**os.environ, "WORKER_PAUSE": "0"}, capture_output=True, text=True)
    calls = (root / "calls").read_text().splitlines()
    assert r.returncode == 0 and len(calls) == 3 and set(calls) == {"-m pku_wbm.campaign --config config/human_gem_campaign.yaml work --kind toy --threads 2 --only u1|2 2"}
    assert "exit code 137" in r.stdout and "exit code 75" in r.stdout
    bad = subprocess.run(["bash", "scripts/worker.sh", "other", "2"], cwd=root, capture_output=True, text=True)
    assert bad.returncode == 2 and "unknown kind" in bad.stderr
