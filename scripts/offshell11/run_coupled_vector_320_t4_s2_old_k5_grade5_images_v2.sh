#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
base=results/direct_splitting_fourform330_d1_20261031
script=scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_old_k5_group_v2.py

wait_for() {
  local path=$1
  local attempt
  for attempt in $(seq 1 360); do
    if [[ -f "$path" ]]; then
      return 0
    fi
    sleep 30
  done
  printf 'Timed out waiting for %s\n' "$path" >&2
  return 1
}

# Limit simultaneous image assembly while the existing transports run.
wait_for "$base/coupled_vector_320_t4_s2_fresh_grade5_old_k5_36_20_24_v2.json"
wait_for "$base/coupled_vector_320_t4_s2_fresh_grade5_old_k5_126_3_6_v2.json"
wait_for "$base/coupled_vector_320_t4_s2_fresh_grade5_old_k6_84n_13_17_v2.json"
wait_for "$base/coupled_vector_320_t4_s2_fresh_grade5_vector_k5_scalar_v1.json"

for start in $(seq 0 2 32); do
  stop=$((start + 2))
  wait_for "$base/coupled_vector_320_t4_s1_old_transport_k5_84_${start}_${stop}_v1.json"
  for branch in 84p 84n; do
    python3 -u "$script" "$branch" "$start" "$stop"
  done
done

for start in $(seq 6 2 36); do
  stop=$((start + 2))
  wait_for "$base/coupled_vector_320_t4_s1_old_transport_k5_126_${start}_${stop}_v1.json"
  python3 -u "$script" 126 "$start" "$stop"
done
