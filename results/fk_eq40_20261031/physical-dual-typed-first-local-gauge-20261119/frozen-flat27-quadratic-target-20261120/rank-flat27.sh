#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 LC_ALL=C
p=$(cat build.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 2; done
sha256sum -c built.sha256
nice -n 8 python3 -u rank_frozen_flat_strict_target.py staged/layout.json . solutions --prime 257 --tail 12000
