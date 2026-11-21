#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
lock="results/scalar_source_certificate_queue/queue.lock"
exec 9>"$lock"
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade14-geometric-stream-v1"
prior="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
grade14="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1/grade14.exe"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
source="cuda/p06_curvature_fourform_longitudinal_membership_v1.cu"
nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE=16 -DP06_LONGITUDINAL=1 \
  "$source" -o "$run/grade16.exe"
for spec in q8-theta30-00010:2 q7-theta28-00100:4 q6-theta26-00010:6 q5-theta24-00100:8 q4-theta22-00010:10 q3-theta20-00100:12 q2-theta18-00010:14 q1-theta16-00100:16; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade14-${name}-longitudinal.bin"
  if [[ "$grade" == 16 ]]; then exe="$run/grade16.exe";
  elif [[ "$grade" == 14 ]]; then exe="$grade14";
  else exe="$prior/grade${grade}.exe"; fi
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
  mutant="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade14-${name}-longitudinal-mutant.bin"
  "$exe" "$pbw" "$b8" "$mutant" \
    "$run/$name-mutation.json" "$run/$name-mutation.bin" \
    >"$run/$name-mutation.log" 2>&1
done
echo "finished $(date -u +%FT%TZ)" >&2
