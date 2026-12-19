#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta21_two_derivative_probe_v1
for order in 2 1 3 4 5 6 8 7 9 10 11 12; do
 echo "starting order=$order time=$(date -u +%FT%TZ)"
 if flock results/scalar_source_certificate_queue/queue.lock "$out/reordered_probe" \
  results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin \
  results/scalar_theta21_reduced_operator_export_v1/device_report.json.bin \
  "$order" "$out/order${order}_report.json" > "$out/order${order}.log" 2>&1; then
  echo "EXACT_FIT_PASSED order=$order time=$(date -u +%FT%TZ)"
  exit 0
 fi
 tail -4 "$out/order${order}.log"
done
echo 'No order passed the checked reconstruction and residual gates.'
exit 1
