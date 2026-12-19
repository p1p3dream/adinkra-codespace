#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1

base=results/direct_splitting_fourform330_d1_20261031
selected="$base/coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json"

check_receipt() {
  python3 - "$1" <<'PY'
import hashlib, json, pathlib, sys
receipt = json.load(open(sys.argv[1]))
assert receipt['passed']
payload = pathlib.Path(receipt['payload'])
assert hashlib.sha256(payload.read_bytes()).hexdigest() == receipt['payload_sha256']
PY
}

while [[ ! -f "$selected" ]]; do
  if ! ps -eo args | grep -F 'bash scripts/offshell11/run_coupled_vector_320_t4_s1_grade4_joint_selected_v1.sh' | grep -v grep >/dev/null; then
    echo 'Selected grade-four queue stopped without a receipt' >&2
    exit 1
  fi
  sleep 30
done
check_receipt "$selected"
if ! python3 - "$selected" <<'PY'
import json, sys
assert json.load(open(sys.argv[1]))['selected_grade4_zero']
PY
then
  echo 'Selected grade-four residual is nonzero; full replay of this candidate is not the next gate.'
  exit 0
fi

defect="$base/coupled_vector_320_t4_s1_grade4_full_defect_v1.json"
if [[ ! -f "$defect" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade4_full_defect_v1.py
fi
check_receipt "$defect"

for group in '0 3' '3 8' '8 12' '12 16' '16 20' '20 24' '24 28' '28 32'; do
  read -r start stop <<< "$group"
  receipt="$base/coupled_vector_320_t4_s1_grade4_joint_k4_84n_${start}_${stop}_full_v1.json"
  if [[ ! -f "$receipt" ]]; then
    python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade4_joint_full_group_v1.py 4 84n "$start" "$stop"
  fi
  check_receipt "$receipt"
  echo "sealed grade-four full $start $stop"
done

receipt="$base/coupled_vector_320_t4_s1_grade4_joint_full_reduce_v1.json"
if [[ ! -f "$receipt" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade4_joint_full_reduce_v1.py
fi
check_receipt "$receipt"
