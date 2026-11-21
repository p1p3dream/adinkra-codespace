#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta20_two_derivative_probe_v1
for family in 1 0; do
 echo "starting family=$family time=$(date -u +%FT%TZ)"
 if flock results/scalar_source_certificate_queue/queue.lock "$out/exact_probe" \
  results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin \
  results/scalar_theta20_top_operator_export_v1/device_report.json.bin \
  "$family" 2 "$out/family${family}_order2_report.json" > "$out/family${family}_order2.log" 2>&1; then
  echo "EXACT_FIT_PASSED family=$family time=$(date -u +%FT%TZ)"
 else
  tail -4 "$out/family${family}_order2.log"
 fi
done
