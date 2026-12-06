#!/usr/bin/env bash
# GPU lane of the programme, in plan order, with the fast path: before an extended or optional stage, skip it if
# the projected finish passes the budget (default 6 h from the start of pre-training). Resumable (DONE markers).
# Order (amended 2026-12-06 16:29 and 16:35, DEVIATIONS.md): every core stage first, then extended stages in the
# plan's keep-order (family finals, Human-GEM transfer, fine-tuning strategies, feature ablations), then optional ones.
# The exploratory distance-labeling run (added 16:35) goes right after the wiring controls.
set -uo pipefail
RUN=${1:?run directory}
BUDGET_MIN=${2:-360}
WAIT_PID=${3:-}
cd "$(dirname "$0")"
export PYTHONWARNINGS=ignore
START=$(stat -c %Y "$RUN/gpu/preflight.json")
log() { echo "[$(date +%T)] $*" | tee -a "$RUN/logs/gpu_lane.log"; }
wait_for() { while [ ! -f "$1" ]; do sleep 30; done; }
stage() {   # name tier est_min
  local name=$1 tier=$2 est=$3
  if [ -f "$RUN/gpu/$name.DONE" ]; then log "skip $name (done)"; return 0; fi
  local now=$(date +%s) el=$(( ($(date +%s) - START) / 60 ))
  if [ "$tier" != core ] && [ $(( el + est )) -gt "$BUDGET_MIN" ]; then
    log "fast path: skip $tier stage $name (elapsed ${el} min + ${est} > ${BUDGET_MIN})"; echo "- $name skipped (fast path, $(date +%T))" >> "$RUN/DEVIATIONS.md"; return 0; fi
  log "start $name ($tier, ~${est} min; elapsed ${el} min)"
  if ! uv run --no-sync python run_programme.py "$RUN" "$name" >> "$RUN/logs/gpu_$name.out" 2>&1; then
    log "FAILED $name (see logs/gpu_$name.out); retrying once"
    uv run --no-sync python run_programme.py "$RUN" "$name" >> "$RUN/logs/gpu_$name.out" 2>&1 || log "FAILED twice: $name"
  fi
}
if [ -n "$WAIT_PID" ]; then log "waiting for running process $WAIT_PID"; while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 20; done; fi
wait_for "$RUN/gpu/pretrain.DONE"
stage d1 core 40
wait_for "$RUN/l2.DONE"
stage midtrain core 27
stage d2 core 22
stage regimes core 75
stage controls core 55
stage labeling extended 12
stage posttrain core 28
stage families extended 32
wait_for "$RUN/l4.DONE"; wait_for "$RUN/l6.DONE"
stage interpret core 50
wait_for "$RUN/atlas_humangem.DONE"; wait_for "$RUN/splits.DONE"
stage humangem extended 22
stage strategies extended 30
stage ablations extended 30
stage midonly optional 40
log "GPU lane finished"
