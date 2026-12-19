#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
df -Pm . | awk 'NR==2{exit !($4>=35000)}'
python3 -u kit/run_frozen_flat30_full_field.py signed anchor fixtures "$prior" kit mod277-wide \
   --prime 277 --min-free-mib 9300 --root-only --root-tail 28672 --peel-address-gib 14
python3 -u kit/run_frozen_flat30_full_field.py "$d3/signed" "$d3/anchor" "$d3/fixtures" "$prior" kit mod277-degree3 \
   --prime 277 --min-free-mib 9000 --root-only
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8200 ]]; do sleep 8; done
python3 -u kit/run_frozen_flat_degree4_sample.py fixtures anchor mod277-degree3 "$prior" "$prior/compile-routes" \
    mod277-wide/dense-rank literal-sample-277 --signed signed --root mod277-wide --limit 18000 \
    --segmented --prime 277 --row-reference "$d3/mod257"
exec python3 -u kit/holdout_frozen_flat_degree4_gaussian.py literal-sample-277 mod277-degree3 "$d3/mod257" \
   signed mod257-wide mod277-wide "$b/common-pivots.json" "$b/exact-pivot-operator" "$b/holdout277" --cpu
