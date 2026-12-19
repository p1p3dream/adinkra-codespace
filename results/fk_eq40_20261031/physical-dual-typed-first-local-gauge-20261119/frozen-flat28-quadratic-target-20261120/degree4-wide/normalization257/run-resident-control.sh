#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
base=normalized257/root-factors
for n in H23 H21; do
  free=3500
  if [[ $n == H21 ]]; then free=8500; fi
  until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $free ]]; do sleep 5; done
  python3 -u kit/verify_frozen_compact_resident_cuda.py "$base/$n" "$base/replay" "$base/compact-resident"     "normalized257/resident-control/$n" --trials 3
done
