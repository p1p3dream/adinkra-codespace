#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
p=$(cat normalization257.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
jq -e '.independent_minor_replay' normalized257/common-pivots.json
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8500 ]]; do sleep 10; done
exec python3 -u kit/cache_frozen_flat_degree4_pivots.py fixtures anchor "$prior" "$prior/compile-routes"     literal-sample normalized257/common-pivots.json normalized257/exact-pivot-operator
