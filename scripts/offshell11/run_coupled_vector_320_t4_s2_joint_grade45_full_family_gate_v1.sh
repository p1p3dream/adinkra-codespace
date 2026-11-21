#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
base=results/direct_splitting_fourform330_d1_20261031

for grade in grade4_holdout fresh_grade5; do
  path="$base/coupled_vector_320_t4_s2_${grade}_old_k5_84n_32_34_v2.json"
  for attempt in $(seq 1 2880); do
    [[ -f "$path" ]] && break
    sleep 30
  done
  [[ -f "$path" ]] || { printf 'Missing final image: %s\n' "$path" >&2; exit 1; }
done

screen_json=$(python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_v2.py)
printf '%s\n' "$screen_json"
screen=$(printf '%s\n' "$screen_json" | python3 -c 'import json,sys; x=json.load(sys.stdin); assert x["columns"]==275; print(x["receipt"])')

exact_json=$(python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2.py "$screen")
printf '%s\n' "$exact_json"
exact=$(printf '%s\n' "$exact_json" | python3 -c 'import json,sys; x=json.load(sys.stdin); assert x["exact_zero"] or x["exact_exclusion"]; print(x["receipt"])')

python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_joint_grade45_full_family_audit_v1.py "$screen" "$exact"
