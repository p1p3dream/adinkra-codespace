#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2
d3=/mnt/data/fk-flat28-degree3.UynwaoTb/mod257
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
python3 -u kit/stage_frozen_flat_degree4_pivots.py literal-sample mod257-wide/dense-rank normalized257
p=$(cat second-field-literal.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8500 ]]; do sleep 10; done
python3 -u kit/run_frozen_flat_degree4_sample.py fixtures anchor "$d3" "$prior"     "$prior/compile-routes" mod257-wide/dense-rank literal-sample-257-negative     --signed signed --root mod257-wide --limit 18000 --segmented --imag-sign -1
for s in plus minus; do
    base=literal-sample
    if [[ $s == minus ]]; then base=literal-sample-257-negative; fi
    python3 -u kit/verify_frozen_flat_degree4_sample_lift.py fixtures anchor "$d3" signed mod257-wide         "$prior" "$prior/compile-routes" "$base" "normalized257/$s" --fixed-pivots normalized257/common-pivots.json
done
