#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1

base=results/direct_splitting_fourform330_d1_20261031
grade3="$base/coupled_vector_320_t4_s1_grade3_joint_full_reduce_v1.json"
while [[ ! -f "$grade3" ]]; do
  if ! ps -eo args | grep -F 'bash scripts/offshell11/run_coupled_vector_320_t4_s1_grade3_joint_full_v1.sh' | grep -v grep >/dev/null; then
    echo 'Full grade-three queue stopped without a receipt' >&2
    exit 1
  fi
  sleep 30
done
python3 - "$grade3" <<'PY'
import json, sys
receipt = json.load(open(sys.argv[1]))
assert receipt['passed'] and receipt['full_grade3_zero']
PY

for group in '0 3' '3 8' '8 12' '12 16' '16 20' '20 24' '24 28' '28 32'; do
  read -r start stop <<< "$group"
  receipt="$base/coupled_vector_320_t4_s1_grade4_joint_k4_84n_${start}_${stop}_selected_v1.json"
  if [[ ! -f "$receipt" ]]; then
    python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade4_joint_selected_group_v1.py "$start" "$stop"
  fi
  python3 - "$receipt" <<'PY'
import hashlib, json, pathlib, sys
receipt = json.load(open(sys.argv[1]))
assert receipt['passed']
payload = pathlib.Path(receipt['payload'])
assert hashlib.sha256(payload.read_bytes()).hexdigest() == receipt['payload_sha256']
PY
done

receipt="$base/coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json"
if [[ ! -f "$receipt" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.py
fi
