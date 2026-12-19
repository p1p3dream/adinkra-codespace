#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
python3 -u kit/run_frozen_flat30_full_field.py signed anchor fixtures "$prior" kit mod269-wide --prime 269 --min-free-mib 8500 --root-only --root-tail 28672 --peel-address-gib 14
exec python3 -u kit/run_frozen_flat30_full_field.py "$d3/signed" "$d3/anchor" "$d3/fixtures" "$prior" kit mod269-degree3 --prime 269 --min-free-mib 8500 --root-only
