#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade24-longitudinal-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
source="cuda/p06_curvature_fourform_longitudinal_membership_v1.cu"

for grade in 8 6 4 2; do
  echo "compile grade ${grade} $(date -u +%FT%TZ)" >&2
  nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE="$grade" \
    -DP06_LONGITUDINAL=1 "$source" -o "$run/grade${grade}.exe"
done

for spec in \
  'q0-theta24:8' \
  'q1-theta26:6' \
  'q2-theta28-00010:4' \
  'q3-theta30:2'; do
  IFS=: read -r name grade <<< "$spec"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-longitudinal-$name.bin"
  for mode in normal replay memcheck synccheck; do
    echo "run $name $mode $(date -u +%FT%TZ)" >&2
    suffix="-$mode"
    if [[ "$mode" == normal ]]; then suffix=""; fi
    report="$run/$name$suffix.json"
    sparse="$run/$name$suffix.bin"
    log="$run/$name-$mode.log"
    if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
      compute-sanitizer --tool "$mode" --error-exitcode 77 \
        "$run/grade${grade}.exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    else
      "$run/grade${grade}.exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    fi
  done
done
echo "finished $(date -u +%FT%TZ)" >&2
