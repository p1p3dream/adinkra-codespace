#!/usr/bin/env bash
set -euo pipefail
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb/mod257
p=$(cat candidate-1408.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 8; done
jq -e '.characteristic_zero_claim and .full_literal_residuals_zero'     "$b/rational-candidate-1408/checked-quartic-full.json" >/dev/null
exec python3 -u kit/seal_frozen_flat28_exact.py classification.json anchor signed     "$d3/audited-degree3.json" "$d3/augmented-minor.u16" "$b/donor-rows-quartic.json"     "$b/denominator-277-holdout.json" "$b/rational-candidate-1408" "$b/rational-candidate-1408/sealed.json"
