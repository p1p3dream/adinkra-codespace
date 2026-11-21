#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta21_reduced_operator_export_v1/device_report.json.bin results/scalar_theta21_two_derivative_probe_v1/exact_order2_report.json.fit.bin)
results/scalar_theta21_frozen_crosscheck_v1/modular_crosscheck "${inputs[@]}" results/scalar_theta21_frozen_crosscheck_v1/device_report.json > results/scalar_theta21_frozen_crosscheck_v1/crosscheck.log 2>&1
echo "independent frozen check passed time=$(date -u +%FT%TZ)"
results/scalar_theta21_two_derivative_fermion_v1/modular_fermion "${inputs[@]}" results/scalar_theta21_two_derivative_fermion_v1/probe_report.json > results/scalar_theta21_two_derivative_fermion_v1/probe.log 2>&1
echo "full determining-sector check passed time=$(date -u +%FT%TZ)"
