#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta28_character_inventory_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -n 9 || { echo 'Existing scalar source queue active; no duplicate launched'; exit 75; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/character_inventory"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta28_character_inventory.cu -o "$binary"
/usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 \
  "$binary" "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
/usr/local/cuda/bin/compute-sanitizer --tool racecheck --error-exitcode 99 \
  "$binary" "$out/solver_racecheck_report.json" > "$out/solver_racecheck.log" 2>&1
python3 scripts/run_scalar_theta28_character_inventory.py .
