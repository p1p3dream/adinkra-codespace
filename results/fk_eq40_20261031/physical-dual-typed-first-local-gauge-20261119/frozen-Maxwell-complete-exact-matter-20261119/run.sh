#!/bin/bash
set -euo pipefail
trap 'echo "terminated in phase ${phase-unset} line $LINENO"' ERR
Q=$1
prior=/tmp/fk-Maxwell-degree31.OeahQ6
full="$Q/Maxwell-full-packet"
export TMPDIR="$Q/temp"
phase=source-and-route-stage
g++ -std=c++17 -O3 scripts/merge_frozen_Maxwell_weighted_routes.cc -o merge-routes
mapfile -t names < <(python3 -c 'import json;print("\n".join(json.load(open("packet.json"))["selected_source_groups"]))')
for j in "${!names[@]}"; do names[j]="$full/${names[j]}"; done
./merge-routes . "${names[@]}" >merged-routes.json
phase=literal-pivot-parity
python3 -u scripts/run_frozen_Maxwell_weighted_gpu.py "$prior" "$prior" . weighted-rows.npz canary --row-export pivot-export.json
python3 -u scripts/stage_frozen_Maxwell_complete_exact.py canary . "$full/rank" canary
phase=bounded-pivot-CRT
cap=$(python3 -c 'import json;print(json.load(open("packet.json"))["source_global_numerator_bound"])')
python3 -u scripts/bound_frozen_Maxwell_weighted.py "$prior" . weighted-rows.npz capacity.json --global-source-bound "$cap"
python3 -u scripts/run_frozen_Maxwell_weighted_gpu.py "$prior" "$prior" . weighted-rows.npz exact-fields --row-export pivot-export.json --capacity capacity.json
phase=exact-gaussian-solve
python3 -u scripts/stage_frozen_Maxwell_complete_exact.py solve . exact-fields capacity.json upper13.json "$full/rank" candidate.json
phase=full-residual
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py prepare candidate.json capacity.json . weighted-rows.npz full-exact-plan.json --complete
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py run "$prior" "$prior" . weighted-rows.npz full-exact-plan.json "$Q/Maxwell-176/libfk_maxwell_integral.so" full-field-residuals --integral-bank --source-partitions source-partitions.json
python3 -u scripts/verify_frozen_Maxwell_176_full_residual_gpu.py seal full-exact-plan.json full-field-residuals sealed-pure-Maxwell-exact.json --rank-plan full-expected-rows.json --capacity capacity.json
touch done
