#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
jq -e '.digits_verified==1408' "$b/prime-power-1408/prime-power-status.json" >/dev/null
jq -e '.all_shared_denominator_successes==1' "$b/rational-fractions-1408.json" >/dev/null
exec python3 -u kit/verify_frozen_flat_degree4_factored.py kit anchor "$d3/signed" "$d3/mod257" signed mod257-wide \
    "$b/common-pivots.json" "$b/prime-power-1408" "$prior" "$b/complete-template" "$b/full-exact-operator" \
    "$b/rational-candidate-1408" --last 1408 --denominator "$b/proposed-denominator-1408.txt" --holdout "$b/holdout269"
