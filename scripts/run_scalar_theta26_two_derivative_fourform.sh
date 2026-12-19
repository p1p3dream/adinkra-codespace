#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta26_two_derivative_fourform_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/two_derivative_fourform"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta26_two_derivative_fourform.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta26_fourform_operator_export_v1/device_report.bin results/scalar_theta26_source_casimir_cache_v1/device_report.bin)
/usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 "$binary" "${inputs[@]}" "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
/usr/local/cuda/bin/compute-sanitizer --tool racecheck --error-exitcode 99 "$binary" "${inputs[@]}" "$out/solver_racecheck_report.json" > "$out/solver_racecheck.log" 2>&1
python3 scripts/run_scalar_theta26_two_derivative_fourform.py .
