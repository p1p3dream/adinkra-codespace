#!/bin/bash
set -euo pipefail
ROOT=/workspace/adynkra-b300-parallel
SRC=$ROOT/source
OUT=$ROOT/output/column74_final
mkdir -p "$OUT"
export PATH=/root/.cargo/bin:/usr/local/cuda-12.8/bin:$PATH
export CUDA_HOME=/usr/local/cuda-12.8
export ADYNKRA_CUDA_ARCH=sm_100
export CUDA_VISIBLE_DEVICES=0
export ADYNKRA_GPU_FX_BATCH_TERMS=131072
export ADYNKRA_GPU_FX_HOST_CAP_BYTES=268435456
export ADYNKRA_GPU_FX_DEVICE_CAP_BYTES=17179869184
export ADYNKRA_GPU_FX_PERSISTENT_LOWERING=1
cd "$SRC"
exec "$SRC/target/release/adinkra-codespace" adynkra-11d-second-momentum-gpu-fx 30001 12 1073741783 "$OUT" 128 0 "$OUT/status.json"
