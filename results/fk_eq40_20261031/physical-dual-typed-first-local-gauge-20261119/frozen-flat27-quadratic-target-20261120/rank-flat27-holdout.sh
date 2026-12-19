#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 LC_ALL=C
mkdir -p field269
nice -n 10 g++ -O3 -DFK_RANK_PRIME=269 -std=c++17 peel_frozen_sparse_gpu_rank.cc -o field269/peel
nice -n 10 /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -DFK_RANK_PRIME=269 -DFK_RANK_DEVICE_ONLY fk_g27_cartan_rank.cu fk_sparse_prime_sketch_rank.cu -lcublas -o field269/sketch
sha256sum field269/peel field269/sketch >field269/built.sha256
nice -n 8 python3 -u rank_frozen_flat_strict_target.py staged/layout.json field269 solutions269 --prime 269 --tail 10000
