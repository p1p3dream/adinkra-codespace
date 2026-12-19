#!/usr/bin/env bash
# Run only after the existing scalar comparison queue releases its lock.
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_graviton_polynomial_lift_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -n 9 || { echo 'Existing scalar source queue is still active; no new work launched'; exit 75; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/graviton_lift"
basis=results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_graviton_polynomial_lift.cu -lcublas -o "$binary"
/usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 \
  "$binary" "$basis" results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
/usr/local/cuda/bin/compute-sanitizer --tool racecheck --kernel-name kns=graviton_lift --error-exitcode 99 \
  "$binary" "$basis" results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin "$out/solver_racecheck_report.json" > "$out/solver_racecheck.log" 2>&1
python3 scripts/run_scalar_graviton_polynomial_lift.py .
