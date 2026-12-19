#!/bin/bash
set -euo pipefail
export PATH=/root/.cargo/bin:/usr/local/cuda-12.8/bin:$PATH
export CUDA_HOME=/usr/local/cuda-12.8
export ADYNKRA_CUDA_ARCH=sm_100
cd /workspace/adynkra-b300-parallel/source
cargo build --release --features cuda --bin adinkra-codespace
