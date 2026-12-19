#!/bin/bash
set -euo pipefail
Q="$1"
export TMPDIR="$Q/temp"
prior=/tmp/fk-Maxwell-degree31.OeahQ6
test -s packet.json
g++ -std=c++17 -O3 scripts/merge_frozen_Maxwell_weighted_routes.cc -o merge-routes
./merge-routes . ../Maxwell-176-D23 ../Maxwell-D23-expanded ../Maxwell-D23-quartic >merged-routes.json
python3 -u scripts/run_frozen_Maxwell_weighted_gpu.py "$prior" "$prior" . weighted-rows.npz canary --row-export pivot-export.json
python3 -u scripts/stage_frozen_Maxwell_D23_exact_pivots.py canary . ../Maxwell-D23-quartic canary
cap=$(python3 -c 'import json;print(json.load(open("packet.json"))["source_global_numerator_bound"])')
python3 -u scripts/bound_frozen_Maxwell_weighted.py "$prior" . weighted-rows.npz capacity.json --global-source-bound "$cap"
python3 -u scripts/run_frozen_Maxwell_weighted_gpu.py "$prior" "$prior" . weighted-rows.npz exact-fields --row-export pivot-export.json --capacity capacity.json
python3 -u scripts/stage_frozen_Maxwell_D23_exact_pivots.py solve . exact-fields capacity.json upper13.json . candidate.json
