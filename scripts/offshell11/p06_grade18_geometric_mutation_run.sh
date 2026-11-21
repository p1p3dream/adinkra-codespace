#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
for spec in q6-theta30-00010:2 q5-theta28-00100:4 q4-theta26-00010:6 q3-theta24-00100:8 q2-theta22-00010:10 q1-theta20-00100:12; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade18-${name}-longitudinal-mutant.bin"
  "$run/grade${grade}.exe" "$pbw" "$b8" "$input" \
    "$run/$name-mutation.json" "$run/$name-mutation.bin" \
    >"$run/$name-mutation.log" 2>&1
  echo "$name mutation $(date -u +%FT%TZ)" >&2
done
