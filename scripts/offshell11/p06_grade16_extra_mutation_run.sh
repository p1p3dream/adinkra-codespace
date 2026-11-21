#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1"
prior="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
for spec in q1-theta18-00100-copy1:14:longitudinal q3-theta22-20100-copy1:10:longitudinal q3-theta22-20100-copy3:10:longitudinal aux-20010-theta24-copy1:8:cyclic-gpu aux-20010-theta24-copy2:8:cyclic-gpu aux-20100-theta26-copy1:6:cyclic-gpu; do
  IFS=: read -r name grade suffix <<<"$spec"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade16-${name}-${suffix}-mutant.bin"
  if [[ "$grade" == 14 ]]; then exe="$run/grade14.exe"; else exe="$prior/grade${grade}.exe"; fi
  "$exe" "$pbw" "$b8" "$input" "$run/$name-mutation.json" "$run/$name-mutation.bin" \
    >"$run/$name-mutation.log" 2>&1
  echo "$name mutation $(date -u +%FT%TZ)" >&2
done
