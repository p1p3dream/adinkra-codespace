#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2
d3=/mnt/data/fk-flat28-degree3.UynwaoTb/mod257
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
p=$(cat second-field-roots.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
for root in mod269-wide mod269-degree3; do
    jq -e '.phase=="complete root basis" and .prime==269' "$root/stage-status.json"
done
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8500 ]]; do sleep 10; done
python3 -u kit/run_frozen_flat_degree4_sample.py fixtures anchor mod269-degree3 "$prior"     "$prior/compile-routes" mod269-wide/dense-rank literal-sample-269     --signed signed --root mod269-wide --limit 18000 --segmented --prime 269 --row-reference "$d3"
if jq -e '.ranks.coeff.rank==.ranks.augmented.rank' literal-sample-269/sample-result.json; then
    python3 -u kit/verify_frozen_flat_degree4_sample_lift.py fixtures anchor mod269-degree3         signed mod269-wide "$prior" "$prior/compile-routes" literal-sample-269 checked-field-lift-269
fi
