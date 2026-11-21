#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
base=results/direct_splitting_fourform330_d1_20261031
script=scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_holdout_old_k5_group_v2.py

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

wait_for "$base/coupled_vector_320_t4_s2_grade4_holdout_old_k5_84n_0_2_v2.json"

for start in $(seq 2 2 32); do
  stop=$((start + 2))
  for branch in 84p 84n; do
    output="$base/coupled_vector_320_t4_s2_grade4_holdout_old_k5_${branch}_${start}_${stop}_v2.json"
    if [[ ! -f "$output" ]]; then
      python3 -u "$script" "$branch" "$start" "$stop"
    fi
  done
done

for group in 0:1 1:3 3:6; do
  start=${group%:*}
  stop=${group#*:}
  python3 -u "$script" 126 "$start" "$stop"
done
for start in $(seq 6 2 36); do
  stop=$((start + 2))
  python3 -u "$script" 126 "$start" "$stop"
done

for group in 0:1 1:4 4:8 8:12 12:16 16:20 20:24; do
  start=${group%:*}
  stop=${group#*:}
  python3 -u "$script" 36 "$start" "$stop"
done
