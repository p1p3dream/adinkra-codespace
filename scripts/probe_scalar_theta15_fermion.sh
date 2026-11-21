#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta15_two_derivative_probe_v1
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
"$out/exact_probe" results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta15_reduced_operator_export_v1/device_report.json.bin 1 "$out/order1_report.json" > "$out/order1.log" 2>&1
