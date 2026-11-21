#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta21_two_derivative_fermion_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/two_derivative_fermion"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta21_two_derivative_modular_fermion.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta21_reduced_operator_export_v1/device_report.json.bin results/scalar_theta21_two_derivative_probe_v1/exact_order2_report.json.fit.bin)
"$binary" "${inputs[@]}" "$out/preflight_report.json" > "$out/preflight.log" 2>&1
/usr/local/cuda/bin/compute-sanitizer --tool memcheck --error-exitcode 99 "$binary" "${inputs[@]}" "$out/memcheck_report.json" > "$out/memcheck.log" 2>&1
/usr/local/cuda/bin/compute-sanitizer --tool synccheck --error-exitcode 99 "$binary" "${inputs[@]}" "$out/synccheck_report.json" > "$out/synccheck.log" 2>&1
python3 scripts/run_scalar_theta21_two_derivative_fermion.py .
