#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
base=results/direct_splitting_fourform330_d1_20261031
script=scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_holdout_old_k5_group_v2.py

run_group() {
  local branch=$1 start=$2 stop=$3
  local receipt="$base/coupled_vector_320_t4_s2_grade4_holdout_old_k5_${branch}_${start}_${stop}_v2.json"
  if [[ ! -f "$receipt" ]]; then
    python3 -u "$script" "$branch" "$start" "$stop"
  fi
}

# Replace the half-position grade-four fallbacks before accepting any joint fit.
for group in 0:1 1:4 4:8 8:12 12:16 16:20 20:24; do
  run_group 36 "${group%:*}" "${group#*:}"
done
for group in 0:1 1:3 3:6 6:8 8:10; do
  run_group 126 "${group%:*}" "${group#*:}"
done
