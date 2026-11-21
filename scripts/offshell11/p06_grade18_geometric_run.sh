#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
source="cuda/p06_curvature_fourform_longitudinal_membership_v1.cu"
for spec in q6-theta30-00010:2 q5-theta28-00100:4 q4-theta26-00010:6 q3-theta24-00100:8 q2-theta22-00010:10 q1-theta20-00100:12; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade18-${name}-longitudinal.bin"
  exe="$run/grade${grade}.exe"
  nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE="$grade" -DP06_LONGITUDINAL=1 \
    "$source" -o "$exe"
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
