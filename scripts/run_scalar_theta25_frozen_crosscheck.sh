#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
wide=results/scalar_theta25_two_derivative_wide_int128_probe_v1
cross=results/scalar_theta25_two_derivative_frozen_crosscheck_v1
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$cross/exit_status.txt"' EXIT
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta25_fermion_global_seed_v1/probe_report.json.operators.bin)
"$wide/wide_probe" "${inputs[@]}" "$wide/frozen_report.json" > "$wide/frozen_report.log" 2>&1
"$cross/crosscheck" "${inputs[@]}" "$wide/frozen_report.json.fit.bin" "$cross/probe_report.json" > "$cross/probe.log" 2>&1
