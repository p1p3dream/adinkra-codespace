#!/usr/bin/env bash
set -euo pipefail
base="$1"; g28="$2"; g30="$3"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export PATH=/usr/local/cuda/bin:$PATH
nvcc -O3 -arch=sm_89 fk_primal_rank_published_v1.cu -o rank-published
sha256sum rank-published > rank-published.sha256
exec python3 -u watch_canonical_primal_publications.py "$base/publication-overlay" "$base"     /dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref rank-published     covariant-prefix-0-26-plus-native-29.json reports --owner 39315 --poll 22     --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4     --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast     --private "28:$g28" --private "29:$base/native-full-g29.uG6386En" --private "30:$g30"
