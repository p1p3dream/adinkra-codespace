#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1"
prior="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
lock="results/scalar_source_certificate_queue/queue.lock"
exec 9>"$lock"
flock -x 9
for spec in q7-theta30-00100:2 q6-theta28-00010:4 q5-theta26-00100:6 q4-theta24-00010:8 q3-theta22-00100:10 q2-theta20-00010:12 q1-theta18-00100:14; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade16-${name}-longitudinal-mutant.bin"
  if [[ "$grade" == 14 ]]; then exe="$run/grade14.exe"; else exe="$prior/grade${grade}.exe"; fi
  "$exe" "$pbw" "$b8" "$input" \
    "$run/$name-mutation.json" "$run/$name-mutation.bin" \
    >"$run/$name-mutation.log" 2>&1
  echo "$name mutation $(date -u +%FT%TZ)" >&2
done
