#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade12-final6-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
g12="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1/grade12.exe"
g10="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1/grade10.exe"
for spec in \
  q4-theta20-20010-copy1:12:actual-image-curvature-fourform-grade12-q4-theta20-20010-copy1-longitudinal \
  q4-theta20-20010-copy2:12:actual-image-curvature-fourform-grade12-q4-theta20-20010-copy2-longitudinal \
  q4-theta20-20010-copy3:12:actual-image-curvature-fourform-grade12-q4-theta20-20010-copy3-longitudinal \
  q5-theta22-30010-copy1:10:actual-image-curvature-fourform-grade12-q5-theta22-30010-copy1-longitudinal \
  q5-theta22-30010-copy2:10:actual-image-curvature-fourform-grade12-q5-theta22-30010-copy2-longitudinal \
  q5-theta22-40100:10:actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal; do
  IFS=: read -r name degree source <<<"$spec"
  if [[ "$degree" == 12 ]]; then exe="$g12"; else exe="$g10"; fi
  input="docs/11d-offshell-work/P06/$source.bin"
  for mode in normal replay memcheck synccheck; do
    suffix="-$mode"; if [[ "$mode" == normal ]]; then suffix=""; fi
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
  mutant="docs/11d-offshell-work/P06/$source-mutant.bin"
  "$exe" "$pbw" "$b8" "$mutant" "$run/$name-mutation.json" \
    "$run/$name-mutation.bin" >"$run/$name-mutation.log" 2>&1
done
echo "finished $(date -u +%FT%TZ)" >&2
