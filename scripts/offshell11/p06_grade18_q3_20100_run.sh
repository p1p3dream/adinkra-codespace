#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade18-hooks-stream-v1"
mkdir -p "$run"
exe="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1/grade8.exe"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu.bin"
for mode in normal replay memcheck synccheck; do
  suffix="-$mode"
  if [[ "$mode" == normal ]]; then suffix=""; fi
  if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
    compute-sanitizer --tool "$mode" --error-exitcode 77 \
      "$exe" "$pbw" "$b8" "$input" "$run/q3-20100$suffix.json" "$run/q3-20100$suffix.bin" \
      >"$run/q3-20100-$mode.log" 2>&1
  else
    "$exe" "$pbw" "$b8" "$input" "$run/q3-20100$suffix.json" "$run/q3-20100$suffix.bin" \
      >"$run/q3-20100-$mode.log" 2>&1
  fi
  echo "q3-20100 $mode $(date -u +%FT%TZ)" >&2
done
input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu-mutant.bin"
"$exe" "$pbw" "$b8" "$input" "$run/q3-20100-mutation.json" "$run/q3-20100-mutation.bin" \
  >"$run/q3-20100-mutation.log" 2>&1
echo "q3-20100 mutation $(date -u +%FT%TZ)" >&2
