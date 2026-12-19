#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1

base=results/direct_splitting_fourform330_d1_20261031
defect="$base/coupled_vector_320_t4_s1_grade3_full_defect_v1.json"

check_receipt() {
  python3 - "$1" <<'PY'
import hashlib, json, pathlib, sys
receipt_path = pathlib.Path(sys.argv[1])
receipt = json.loads(receipt_path.read_text())
assert receipt['passed']
payload = pathlib.Path(receipt['payload'])
assert payload.exists()
assert hashlib.sha256(payload.read_bytes()).hexdigest() == receipt['payload_sha256']
PY
}

while [[ ! -f "$defect" ]]; do
  if ! ps -eo args | grep -F 'python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_full_defect_v1.py' | grep -v grep >/dev/null; then
    echo 'Full defect job stopped without a receipt' >&2
    exit 1
  fi
  sleep 30
done
check_receipt "$defect"

residual="$base/coupled_vector_320_t4_s1_grade3_full_residual_v1.json"
if [[ ! -f "$residual" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_full_residual_v1.py
fi
check_receipt "$residual"

groups=(
  '3 36 0 15'
  '3 126 0 5'
  '3 126 5 10'
  '3 126 10 15'
  '3 126 15 20'
  '4 84n 0 3'
  '4 84n 3 8'
  '4 84n 8 12'
  '4 84n 12 16'
  '4 84n 16 20'
  '4 84n 20 24'
  '4 84n 24 28'
  '4 84n 28 32'
)
for group in "${groups[@]}"; do
  read -r k branch start stop <<< "$group"
  receipt="$base/coupled_vector_320_t4_s1_grade3_joint_k${k}_${branch}_${start}_${stop}_full_v1.json"
  if [[ ! -f "$receipt" ]]; then
    python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_joint_full_group_v1.py "$k" "$branch" "$start" "$stop"
  fi
  check_receipt "$receipt"
  echo "sealed $k $branch $start $stop"
done

audit="$base/coupled_vector_320_t4_s1_grade3_joint_full_restriction_audit_v1.json"
if [[ ! -f "$audit" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_joint_full_restriction_audit_v1.py
fi
python3 - "$audit" <<'PY'
import json, sys
assert json.load(open(sys.argv[1]))['passed']
PY

reduced="$base/coupled_vector_320_t4_s1_grade3_joint_full_reduce_v1.json"
if [[ ! -f "$reduced" ]]; then
  python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_joint_full_reduce_v1.py
fi
check_receipt "$reduced"
