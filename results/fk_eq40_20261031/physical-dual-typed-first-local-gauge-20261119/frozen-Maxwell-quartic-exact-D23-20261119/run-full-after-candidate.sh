#!/bin/bash
set -euo pipefail
Q="$1"
prior=/tmp/fk-Maxwell-degree31.OeahQ6
export TMPDIR="$Q/temp"
pid=$(<exact-pivots.pid)
while ! test -s candidate.json; do
  state=$(ps -p "$pid" -o stat= || :)
  if [ -z "$state" ] || [[ "$state" == Z* ]]; then
    echo "Exact pivot process reached terminal state without a rational candidate"
    exit 1
  fi
  sleep 10
done
python3 -m json.tool candidate.json >/dev/null
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py prepare candidate.json capacity.json . weighted-rows.npz full-exact-plan.json --d23
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py run "$prior" "$prior" . weighted-rows.npz full-exact-plan.json "$Q/Maxwell-176/libfk_maxwell_integral.so" full-field-residuals --integral-bank --source-partitions source-partitions.json
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py seal full-exact-plan.json full-field-residuals sealed-quartic-exact-D23.json --rank-plan full-expected-rows.json --capacity capacity.json
