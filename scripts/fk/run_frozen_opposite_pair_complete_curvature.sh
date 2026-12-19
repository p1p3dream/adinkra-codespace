#!/usr/bin/env bash
# Assemble the three literal curvature blocks on one complete quadratic source packet.
set -euo pipefail
if [ "$#" -ne 2 ]; then echo "usage: $0 RESULT_ROOT {Einstein|Rarita}" >&2; exit 2; fi
root=$1
sector=$2
o=$root/physical-fk-frozen-opposite-pair-highest-20261120
d=$root/physical-fk-frozen-universal-orthogonal-pair-20261120
a=$root/physical-fk-pure-primitive-source-20261119
here=$(cd "$(dirname "$0")" && pwd)
case "$sector" in
  Einstein)
    old=(Einstein-H29 Einstein-H27 Einstein-H13-15 Einstein-scale)
    gpu=(Einstein-H17 Einstein-H19 Einstein-H21 Einstein-H23 Einstein-H25)
    ;;
  Rarita)
    old=(Rarita-H30 Rarita-H28 Rarita-H14-16 Rarita-scale)
    gpu=(Rarita-H18 Rarita-H20 Rarita-H22 Rarita-H24 Rarita-H26)
    ;;
  *) exit 2 ;;
esac
args=()
for x in "${old[@]}"; do args+=(--input "$o/$x"); done
deadline=$(( $(date +%s) + 3600 ))
for x in "${gpu[@]}"; do
  until [ -s "$o/$x-GPU/verified.json" ]; do
    if [ "$(date +%s)" -ge "$deadline" ]; then echo "missing device seal: $x" >&2; exit 3; fi
    sleep 5
  done
  args+=(--gpu-input "$o/$x-stage" "$o/$x-GPU")
done
m=$a/null-metric-clifford-fixture.json
c=$a/null-clifford-section-complete-fixture.json
p=$a/strict-A3-formal-plan.bin
r=$d/divided-gravity-separating-rows.json
g=$d/divided-fourform-separating-rows.json
f=$(mktemp -d "$o/$sector-complete.XXXXXXXX")
printf '%s\n' "$f" | tee "$o/$sector-complete-latest.txt"
python3 "$here/apply_frozen_opposite_pair_metric_rows.py" "$c" "$m" "$r" "$f/metric" --sector "$sector" "${args[@]}"
python3 "$here/apply_frozen_opposite_pair_fourform_rows.py" "$c" "$m" "$p" "$g" "$f/fourform" --sector "$sector" "${args[@]}"
python3 "$here/apply_frozen_opposite_pair_rarita_rows.py" "$c" "$m" "$p" "$r" "$f/rarita" --sector "$sector" "${args[@]}"
