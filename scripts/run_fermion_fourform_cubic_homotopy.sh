#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/fermion_fourform_cubic_homotopy_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/fermion_fourform_cubic_homotopy.cu -lcublas -o "$out/fg_cubic"
python3 scripts/run_fermion_fourform_cubic_homotopy.py .
