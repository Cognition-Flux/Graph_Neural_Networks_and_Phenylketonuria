"""Run one GPU-lane stage of the programme in a fresh process (resumable through RUN/gpu/<stage>.DONE).

    uv run --no-sync python run_programme.py RUN pretrain
    uv run --no-sync python run_programme.py RUN d1
    ...
Stages: pretrain d1 midtrain d2 regimes controls families strategies ablations midonly posttrain humangem
        baselines interpret freeze evaluate figures
"""

from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)

import torch  # noqa: E402

from pku_poc import programme as PG  # noqa: E402
from pku_wbm.screen.stages import load_cfg  # noqa: E402


def main() -> None:
    run = Path(sys.argv[1])
    stage = sys.argv[2]
    cfg = load_cfg(run / "config.yaml")
    steps = json.loads((run / "gpu" / "preflight.json").read_text())["steps"] if (run / "gpu" / "preflight.json").exists() else 800
    (run / "gpu").mkdir(parents=True, exist_ok=True)
    ctx = PG.Ctx(run=run, cfg=cfg, steps=steps, log_path=run / "logs" / f"gpu_{stage}.log")
    if ctx.done(stage):
        ctx.log(f"{stage}: already done")
        return
    torch.backends.cuda.matmul.allow_tf32 = True
    t0 = time.time()
    fn = getattr(PG, f"run_{stage}", None)
    if fn is None:
        raise SystemExit(f"unknown stage {stage}")
    fn(ctx)
    ctx.log(f"{stage}: finished in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
