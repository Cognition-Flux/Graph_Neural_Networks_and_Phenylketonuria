#!/usr/bin/env bash
# Commit exactly these paths (given from the repository root) and push. Safe with several agents in one tree.
set -euo pipefail
(( $# >= 2 )) || { echo 'usage: checkpoint.sh "message" path...' >&2; exit 2; }
cd "$(git rev-parse --show-toplevel)"; msg=$1; shift; P=("$@")
no(){ echo "refused: $1" >&2; git reset -q -- "${P[@]}"; exit 2; }
export GIT_TERMINAL_PROMPT=0
[[ $(git branch --show-current) == feat/infant-wbm-humangem ]] || { echo "refused: wrong branch" >&2; exit 2; }
exec 9>"$(git rev-parse --git-path hgs.lock)"; flock -w 900 9 || { echo "busy: another checkpoint holds the lock" >&2; exit 3; }
git add -A -- "${P[@]}"
names(){ git -c core.quotePath=false diff --cached --no-renames --name-only "$@" -- "${P[@]}"; }
while IFS= read -r f; do
  [[ $f == infant_wbm/* ]] || no "outside infant_wbm: $f"
  [[ $f != "infant_wbm/reports/Foundation graph model - "* ]] || no "belongs to the user: $f"
done < <(names)
mapfile -t F < <(names --diff-filter=ACM)
for f in "${F[@]}"; do (( $(stat -c %s -- "$f") <= 5000000 )) || no "over 5 MB: $f"; done
private='(^|[^[:alnum:]])/home/[a-z]+|-home-[a-z]+-|@gmail[.]com|sk-ant-[a-z0-9]|AKIA[0-9A-Z]{16}|PRIVATE[ ]KEY'
if (( ${#F[@]} )); then rc=0; git --literal-pathspecs grep --cached -nIE "$private" -- "${F[@]}" || rc=$?; (( rc == 1 )) || no "private data, or the scan failed"; fi
git diff --cached --quiet -- "${P[@]}" || git commit -q -m "$msg" -- "${P[@]}" 9>&-
timeout 120 git push -q origin HEAD 9>&- || { echo "committed, NOT pushed: read the error above" >&2; exit 4; }
