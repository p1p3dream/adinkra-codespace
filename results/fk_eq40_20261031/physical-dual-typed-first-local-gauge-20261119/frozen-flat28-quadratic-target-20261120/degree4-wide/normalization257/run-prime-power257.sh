#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
for tracker in gaussian257.pid exact-pivot-operator.pid root-factor257.pid; do
    p=$(cat "$tracker")
    while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
done
b=normalized257
jq -e '.full_lift_checked_in_both_embeddings' "$b/gaussian/gaussian-residue.json" >/dev/null
jq -e '.characteristic_zero_operator' "$b/exact-pivot-operator/checked-exact-pivots.json" >/dev/null
for k in H23 scale24 H21 scale22; do test -s "$b/root-factors/$k/factors.sha256"; done
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 9000 ]]; do sleep 15; done
exec python3 -u kit/lift_frozen_flat_degree4_prime_power.py anchor "$d3/signed" "$d3/mod257" signed mod257-wide     "$b/common-pivots.json" "$b/gaussian" "$b/exact-pivot-operator" "$b/root-factors"     literal-sample/geometry/source-keys.u32 "$b/prime-power-001" --digits 32
