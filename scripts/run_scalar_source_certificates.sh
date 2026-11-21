#!/usr/bin/env bash
# Bounded constrained-source validation, with a duplicate-work lock.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -n 9 || { echo 'Scalar source certificate queue already running'; exit 0; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > results/scalar_source_certificate_queue/exit_status.txt' EXIT
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/physical_null_graviton_arrow_v1/device_report.json.bin results/physical_null_susy_closure_v1/device_report.json.bin)
for suite in physical_spin9_covariance scalar_null_subquotient; do
  out="results/${suite}_v1"
  mkdir -p "$out"
  case "$suite" in
    physical_spin9_covariance) binary=spin9_covariance; filter=covariance_race_probe;;
    scalar_null_subquotient) binary=scalar_null; filter=defect4rank;;
  esac
  printf '%s compiling %s\n' "$(date -u +%FT%TZ)" "$suite"
  /usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 "cuda/$suite.cu" -o "$out/$binary"
  /usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 "$out/$binary" "${inputs[@]}" "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
  /usr/local/cuda/bin/compute-sanitizer --tool racecheck --kernel-name "kns=$filter" --error-exitcode 99 "$out/$binary" "${inputs[@]}" "$out/solver_racecheck_report.json" > "$out/solver_racecheck.log" 2>&1
  python3 "scripts/run_$suite.py" .
  printf '%s completed %s\n' "$(date -u +%FT%TZ)" "$suite"
done
