#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
for family in 1 0; do
 name=weyl; [[ "$family" == 1 ]] || name=fourform
 inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta20_top_operator_export_v1/device_report.json.bin "$family" "results/scalar_theta20_two_derivative_probe_v1/family${family}_order2_report.json.fit.bin")
 results/scalar_theta20_frozen_crosscheck_v1/crosscheck "${inputs[@]}" "results/scalar_theta20_frozen_crosscheck_v1/${name}_report.json" > "results/scalar_theta20_frozen_crosscheck_v1/${name}.log" 2>&1
 echo "independent check passed family=$family time=$(date -u +%FT%TZ)"
 "results/scalar_theta20_${name}_v1/curvature" "${inputs[@]}" "results/scalar_theta20_${name}_v1/probe_report.json" > "results/scalar_theta20_${name}_v1/probe.log" 2>&1
 echo "full determining-sector check passed family=$family time=$(date -u +%FT%TZ)"
done
