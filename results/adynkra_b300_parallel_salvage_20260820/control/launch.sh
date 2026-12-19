#!/bin/bash
set -euo pipefail
ROOT=/workspace/adynkra-b300-parallel
SRC=$ROOT/source
BIN=$SRC/target/release/adinkra-codespace
export PATH=/root/.cargo/bin:/usr/local/cuda-12.8/bin:$PATH
export CUDA_HOME=/usr/local/cuda-12.8
export ADYNKRA_CUDA_ARCH=sm_100
export CUDA_VISIBLE_DEVICES=0
export CUDA_MPS_PIPE_DIRECTORY=$ROOT/control/mps-pipe
export CUDA_MPS_LOG_DIRECTORY=$ROOT/control/mps-log
mkdir -p "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY"
if command -v nvidia-cuda-mps-control >/dev/null; then
  nvidia-cuda-mps-control -d
  echo MPS_ENABLED > $ROOT/control/mps.status
else
  echo MPS_UNAVAILABLE > $ROOT/control/mps.status
fi
export ADYNKRA_GPU_FX_BATCH_TERMS=131072
export ADYNKRA_GPU_FX_HOST_CAP_BYTES=268435456
export ADYNKRA_GPU_FX_DEVICE_CAP_BYTES=17179869184
export ADYNKRA_GPU_FX_PERSISTENT_LOWERING=1
cd "$SRC"
nohup "$BIN" adynkra-11d-second-momentum-gpu-fx 30001 10 1073741783 "$ROOT/output/column72" 128 0 "$ROOT/output/column72/status.json" > "$ROOT/output/column72/run.log" 2>&1 &
echo $! > "$ROOT/control/column72.pid"
nohup "$BIN" adynkra-11d-second-momentum-gpu-fx 30001 12 1073741783 "$ROOT/output/column74" 128 0 "$ROOT/output/column74/status.json" > "$ROOT/output/column74/run.log" 2>&1 &
echo $! > "$ROOT/control/column74.pid"
printf "column72=%s\ncolumn74=%s\n" "$(cat $ROOT/control/column72.pid)" "$(cat $ROOT/control/column74.pid)"
