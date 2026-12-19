#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/physical_cartan_gauge_relations_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/physical_cartan_gauge_relations.cu -o "$out/cartan_relations"
python3 scripts/run_physical_cartan_gauge_relations.py .
