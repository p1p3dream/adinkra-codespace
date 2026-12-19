#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta18_frozen_crosscheck_v1
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
for family in 1 0; do
 if [[ "$family" == 1 ]]; then name=weyl; else name=fourform; fi
 inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta18_top_operator_export_v1/device_report.json.bin "$family" "results/scalar_theta18_two_derivative_probe_v1/family${family}_order1_report.json.fit.bin")
 "$out/crosscheck" "${inputs[@]}" "$out/${name}_report.json" > "$out/$name.log" 2>&1
 results/scalar_theta18_weyl_v1/curvature "${inputs[@]}" "results/scalar_theta18_${name}_v1/probe_report.json" > "results/scalar_theta18_${name}_v1/probe.log" 2>&1
done
