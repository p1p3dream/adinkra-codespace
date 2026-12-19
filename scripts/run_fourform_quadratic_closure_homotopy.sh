#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/fourform_quadratic_closure_homotopy_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/fourform_quadratic_closure_homotopy.cu -lcublas -o "$out/gg_homotopy"
python3 scripts/run_fourform_quadratic_closure_homotopy.py .
