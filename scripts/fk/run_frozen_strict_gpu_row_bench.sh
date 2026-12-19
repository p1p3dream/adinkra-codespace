#!/usr/bin/env bash
# A private staged workspace, with no effect on the full cubic queue.
set -euo pipefail
if [ "$#" != 1 ]; then echo "usage: $0 STAGED_WORKSPACE" >&2; exit 2; fi
cd "$1"
export OPENBLAS_NUM_THREADS=16
exe=(/usr/bin/python3 -u scripts/apply_frozen_opposite_pair_rarita_rows.py
     null-clifford-section-complete-fixture.json null-metric-clifford-fixture.json
     strict-A3-formal-plan.bin divided-gravity-separating-rows.json)
gpu=(--cuda-exterior ./libstrict-fused.so --cuda-literal)
upper=(--sector Rarita --input Rarita-linear-H28 --input Rarita-linear-scale29 --rarita-grades 32)
quad=(--sector Rarita)
for k in Rarita-H30 Rarita-H28 Rarita-H14-16 Rarita-scale; do quad+=(--input "$k"); done
for g in 18 20 22 24 26; do quad+=(--gpu-input "Rarita-H$g-stage" "Rarita-H$g-GPU"); done
parity() {
  local ref=$1 dst=$2 ext f
  for f in "$ref"/receipt.json "$ref"/rows-*.json; do
    ext=${f##*/}
    cmp "$f" "$dst/$ext"
  done
  printf 'Exact row and receipt parity: %s\n' "$dst"
  cat "$dst/timing.json"
}
"${exe[@]}" quad-cuda-fused "${quad[@]}" "${gpu[@]}"
parity quadratic-certified/rarita quad-cuda-fused
for k in 0 1 2 3; do
  args=()
  if [ "$k" = 1 ] || [ "$k" = 2 ]; then args=("${gpu[@]}"); fi
  f=upper-wall-abba-$k
  "${exe[@]}" "$f" "${upper[@]}" "${args[@]}"
  parity Rarita-linear-upper-R "$f"
done
"${exe[@]}" quad-cpu-reference "${quad[@]}"
parity quadratic-certified/rarita quad-cpu-reference
