#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
lock="results/scalar_source_certificate_queue/queue.lock"
exec 9>"$lock"
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1"
prior="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
source="cuda/p06_curvature_fourform_longitudinal_membership_v1.cu"
nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE=14 -DP06_LONGITUDINAL=1 \
  "$source" -o "$run/grade14.exe"
for spec in q7-theta30-00100:2 q6-theta28-00010:4 q5-theta26-00100:6 q4-theta24-00010:8 q3-theta22-00100:10 q2-theta20-00010:12 q1-theta18-00100:14; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade16-${name}-longitudinal.bin"
  if [[ "$grade" == 14 ]]; then exe="$run/grade14.exe"; else exe="$prior/grade${grade}.exe"; fi
  for mode in normal replay memcheck synccheck; do
    echo "$name $mode $(date -u +%FT%TZ)" >&2
    suffix="-$mode"
    if [[ "$mode" == normal ]]; then suffix=""; fi
    report="$run/$name$suffix.json"
    sparse="$run/$name$suffix.bin"
    log="$run/$name-$mode.log"
    if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
      compute-sanitizer --tool "$mode" --error-exitcode 77 \
        "$exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    else
      "$exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    fi
  done
done
echo "finished $(date -u +%FT%TZ)" >&2
