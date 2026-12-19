#!/usr/bin/env bash
set -euo pipefail
prior="$1"
old="$HOME/adynkra-runs/primal-p3-preflight.rvmCoJ"
ranker=/tmp/fk-canonical-prefix-audit-20261119/fk_primal_rank_published
p=$(cat shadow.pid)
for i in $(seq 1 240); do
    test ! -s finished_utc || break
    status=$(ps -p "$p" -o stat=) || { echo 'Corrected worker ended without complete publication'; exit 1; }
    [[ "$status" != Z* ]] || { echo 'Corrected worker ended without complete publication'; exit 1; }
    sleep 10
done
test -s finished_utc
"$HOME/openlifu-env/bin/python" audit/audit_canonical_primal_covariant_merge.py \
    "$old" audit/ref --replacement "$prior" --replacement fast \
    --end-group 21 --gpu-binary "$ranker" > audit/covariant-prefix-0-21.json.tmp
mv audit/covariant-prefix-0-21.json.tmp audit/covariant-prefix-0-21.json
date -u +%FT%TZ > audit/finished_utc
