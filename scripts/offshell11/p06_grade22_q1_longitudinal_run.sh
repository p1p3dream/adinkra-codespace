#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade22-q1-longitudinal-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
source="cuda/p06_curvature_fourform_longitudinal_membership_v1.cu"
input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade22-q1-theta24-longitudinal.bin"
nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE=8 \
  -DP06_LONGITUDINAL=1 "$source" -o "$run/grade8.exe"
for mode in normal replay memcheck synccheck; do
  echo "run $mode $(date -u +%FT%TZ)" >&2
  suffix="-$mode"
  if [[ "$mode" == normal ]]; then suffix=""; fi
  report="$run/q1-theta24$suffix.json"
  sparse="$run/q1-theta24$suffix.bin"
  log="$run/q1-theta24-$mode.log"
  if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
    compute-sanitizer --tool "$mode" --error-exitcode 77 \
      "$run/grade8.exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
  else
    "$run/grade8.exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
  fi
done
echo "finished $(date -u +%FT%TZ)" >&2
