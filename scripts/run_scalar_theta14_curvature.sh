#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-}" in
 weyl) family=1; frozen=family1_order1_report.json.fit.bin;;
 fourform) family=0; frozen=family0_order1_report.json.fit.bin;;
 *) echo 'usage: run_scalar_theta14_curvature.sh weyl|fourform' >&2; exit 2;;
esac
out=results/scalar_theta14_${1}_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/curvature"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta14_two_derivative_curvature.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta14_top_operator_export_v1/device_report.json.bin "$family" "results/scalar_theta14_two_derivative_probe_v1/$frozen")
"$binary" "${inputs[@]}" "$out/preflight_report.json" > "$out/preflight.log" 2>&1
for mode in memcheck synccheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$binary" "${inputs[@]}" "$out/${mode}_report.json" > "$out/$mode.log" 2>&1
done
python3 scripts/run_scalar_theta14_curvature.py . --family "$family"
