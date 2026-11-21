#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta14_two_derivative_probe_v1
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
"$out/exact_probe" results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta14_top_operator_export_v1/device_report.json.bin 0 1 "$out/family0_order1_report.json" > "$out/family0_order1.log" 2>&1
results/scalar_theta14_frozen_crosscheck_v1/crosscheck results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta14_top_operator_export_v1/device_report.json.bin 0 "$out/family0_order1_report.json.fit.bin" results/scalar_theta14_frozen_crosscheck_v1/fourform_report.json > results/scalar_theta14_frozen_crosscheck_v1/fourform.log 2>&1
results/scalar_theta14_fourform_v1/curvature results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta14_top_operator_export_v1/device_report.json.bin 0 "$out/family0_order1_report.json.fit.bin" results/scalar_theta14_fourform_v1/probe_report.json > results/scalar_theta14_fourform_v1/probe.log 2>&1
