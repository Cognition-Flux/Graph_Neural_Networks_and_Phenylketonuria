#!/usr/bin/env bash
# CPU lane of the programme: exact LP label sets after the redHUMAN atlas. Resumable through DONE markers.
set -euo pipefail
RUN=${1:?run directory}
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
S="uv run --no-sync python -m pku_wbm.screen.stages"
C=poc/config/programme.yaml
step() { local name=$1; shift; if [ -f "$RUN/$name.DONE" ]; then echo "skip $name"; else echo "== $name $(date +%T)"; "$@"; fi; }
step atlas_redhuman $S atlas --config $C --run "$RUN" --kind redhuman
step splits $S splits --config $C --run "$RUN"
step qa_redhuman $S qa --config $C --run "$RUN" --kind redhuman
step l2 $S l2 --config $C --run "$RUN"
step network_humangem $S network --config $C --run "$RUN" --kind humangem
step atlas_humangem $S atlas --config $C --run "$RUN" --kind humangem --max-defects 200
echo "== splits (with Human-GEM) $(date +%T)"; rm -f "$RUN/splits.DONE"; $S splits --config $C --run "$RUN"
step l6 $S l6 --config $C --run "$RUN"
step l4 $S l4 --config $C --run "$RUN"
echo "CPU lane done $(date +%T)"
