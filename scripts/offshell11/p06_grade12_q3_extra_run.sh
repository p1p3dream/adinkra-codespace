#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade12-partial23-stream-v1"
mkdir -p "$run"
name="q3-theta18-00100-extra"
input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-q3-theta18-00100-copy1-longitudinal.bin"
mutant="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-q3-theta18-00100-copy1-longitudinal-mutant.bin"
exe="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1/grade14.exe"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
for mode in normal replay memcheck synccheck; do
  suffix="-$mode"
  if [[ "$mode" == normal ]]; then suffix=""; fi
  echo "$name $mode $(date -u +%FT%TZ)" >&2
  if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
    compute-sanitizer --tool "$mode" --error-exitcode 77 "$exe" "$pbw" "$b8" "$input" \
      "$run/$name$suffix.json" "$run/$name$suffix.bin" >"$run/$name-$mode.log" 2>&1
  else
    "$exe" "$pbw" "$b8" "$input" "$run/$name$suffix.json" "$run/$name$suffix.bin" \
      >"$run/$name-$mode.log" 2>&1
  fi
done
"$exe" "$pbw" "$b8" "$mutant" "$run/$name-mutation.json" \
  "$run/$name-mutation.bin" >"$run/$name-mutation.log" 2>&1
echo "finished $(date -u +%FT%TZ)" >&2
