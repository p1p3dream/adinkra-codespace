#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
run="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1"
prior="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
for spec in aux-20010-theta24-copy1:8 aux-20010-theta24-copy2:8 aux-20100-theta26-copy1:6; do
  name="${spec%%:*}"
  grade="${spec##*:}"
  input="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade16-${name}-cyclic-gpu.bin"
  exe="$prior/grade${grade}.exe"
  for mode in normal replay memcheck synccheck; do
    suffix="-$mode"
    if [[ "$mode" == normal ]]; then suffix=""; fi
    report="$run/$name$suffix.json"
    sparse="$run/$name$suffix.bin"
    log="$run/$name-$mode.log"
    echo "$name $mode $(date -u +%FT%TZ)" >&2
    if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
      compute-sanitizer --tool "$mode" --error-exitcode 77 \
        "$exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    else
      "$exe" "$pbw" "$b8" "$input" "$report" "$sparse" >"$log" 2>&1
    fi
  done
done
