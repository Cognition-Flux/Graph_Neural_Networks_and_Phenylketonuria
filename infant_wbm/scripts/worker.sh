#!/usr/bin/env bash
# Work on one kind of unit until nothing is left: worker.sh KIND THREADS [campaign options]. Several may run at once.
# A worker that dies, or whose code changed, starts again: up to 5 times, waiting longer each time.
set -uo pipefail
(( $# >= 2 )) || { echo "usage: worker.sh KIND THREADS [work options]" >&2; exit 2; }
kind=$1 threads=$2; shift 2
cd "$(dirname "$(readlink -f "$0")")/.."
python=$(.venv/bin/python - "$kind" "${CAMPAIGN_CONFIG:-config/human_gem_campaign.yaml}" <<'PY'
import sys, yaml
print(yaml.safe_load(open(sys.argv[2]))["kinds"][sys.argv[1]]["python"])
PY
) || { echo "unknown kind: $kind" >&2; exit 2; }
export OMP_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=$threads MKL_NUM_THREADS=$threads NUMBA_NUM_THREADS=$threads PYTHONUNBUFFERED=1
for try in 0 1 2 3 4 5; do
  (( try )) && { wait=$(( ${WORKER_PAUSE:-10} * 2 ** (try - 1) )); echo "worker $kind: exit code $rc; start again ($try of 5) in $wait s"; sleep "$wait"; }
  "$python" -m pku_wbm.campaign --config "${CAMPAIGN_CONFIG:-config/human_gem_campaign.yaml}" work --kind "$kind" --threads "$threads" "$@"
  rc=$?
  (( rc == 0 )) && { echo "worker $kind: nothing left to do"; exit 0; }
done
echo "worker $kind: gave up after 5 new starts, last exit code $rc" >&2
exit "$rc"
