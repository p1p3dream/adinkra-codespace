#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
base=results/direct_splitting_fourform330_d1_20261031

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

run_image() {
  local grade=$1 branch=$2 start=$3 stop=$4
  local stem script
  if [[ "$grade" == 5 ]]; then
    stem=coupled_vector_320_t4_s2_fresh_grade5_old_k5
    script=scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_old_k5_group_v2.py
  else
    stem=coupled_vector_320_t4_s2_grade4_holdout_old_k5
    script=scripts/offshell11/direct_splitting_coupled_vector_320_t4_s2_holdout_old_k5_group_v2.py
  fi
  if [[ ! -f "$base/${stem}_${branch}_${start}_${stop}_v2.json" ]]; then
    python3 -u "$script" "$branch" "$start" "$stop"
  fi
}

grade=${1:?Usage: $0 4|5}
case "$grade" in
  4) wait_for "$base/coupled_vector_320_t4_s2_grade4_holdout_old_k5_84p_8_10_v2.json" ;;
  5) wait_for "$base/coupled_vector_320_t4_s2_fresh_grade5_old_k5_84p_8_10_v2.json" ;;
  *) exit 2 ;;
esac

# The 126 images are active on the present guard, so finish them first.
for start in $(seq 10 2 36); do
  run_image "$grade" 126 "$start" "$((start + 2))"
done
for branch in 84p 84n; do
  for start in $(seq 0 2 32); do
    run_image "$grade" "$branch" "$start" "$((start + 2))"
  done
done
if [[ "$grade" == 4 ]]; then
  for group in 0:1 1:3 3:6 6:8 8:10; do
    run_image 4 126 "${group%:*}" "${group#*:}"
  done
  for group in 0:1 1:4 4:8 8:12 12:16 16:20 20:24; do
    run_image 4 36 "${group%:*}" "${group#*:}"
  done
fi
