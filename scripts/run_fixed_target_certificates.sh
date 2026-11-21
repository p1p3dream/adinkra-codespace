#!/usr/bin/env bash
# Bounded, resumable validation queue. Lock prevents duplicate GPU work.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/fixed_target_certificate_queue
exec 9>results/fixed_target_certificate_queue/queue.lock
flock -n 9 || { echo 'Certificate queue already running'; exit 0; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > results/fixed_target_certificate_queue/exit_status.txt' EXIT
for suite in vector_spinor_covariant_algebra timelike_common_parent_obstruction; do
  out="results/${suite}_v1"
  mkdir -p "$out"
  case "$suite" in
    vector_spinor_covariant_algebra) binary=vsalg; extra=();;
    timelike_common_parent_obstruction) binary=parent_obstruction; extra=(-lcublas);;
  esac
  printf '%s compiling %s\n' "$(date -u +%FT%TZ)" "$suite"
  /usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 "cuda/$suite.cu" "${extra[@]}" -o "$out/$binary"
  /usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 "$out/$binary" \
    results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
  /usr/local/cuda/bin/compute-sanitizer --tool racecheck --kernel-name kns=defect4rank --error-exitcode 99 "$out/$binary" \
    results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin "$out/solver_racecheck_report.json" > "$out/solver_racecheck.log" 2>&1
  python3 "scripts/run_$suite.py" .
  printf '%s completed %s\n' "$(date -u +%FT%TZ)" "$suite"
done
