#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade12-partial17-stream-v1"
mkdir -p "$run"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
g18="docs/11d-offshell-work/P06/curvature-fourform-grade12-geometric-stream-v1/grade18.exe"
g16="docs/11d-offshell-work/P06/curvature-fourform-grade14-geometric-stream-v1/grade16.exe"
g14="docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1/grade14.exe"
g12="docs/11d-offshell-work/P06/curvature-fourform-grade18-geometric-stream-v1/grade12.exe"
for spec in \
  q1-theta14-00100-extra:18:actual-image-curvature-fourform-grade12-q1-theta14-00100-copy1-longitudinal \
  q2-theta16-00010-extra:16:actual-image-curvature-fourform-grade12-q2-theta16-00010-copy1-longitudinal \
  q2-theta16-10100:16:actual-image-curvature-fourform-grade12-q2-theta16-10100-longitudinal \
  q3-theta18-10010:14:actual-image-curvature-fourform-grade12-q3-theta18-10010-longitudinal \
  q3-theta18-20100-copy1:14:actual-image-curvature-fourform-grade12-q3-theta18-20100-copy1-longitudinal \
  q3-theta18-20100-copy2:14:actual-image-curvature-fourform-grade12-q3-theta18-20100-copy2-longitudinal \
  q3-theta18-20100-copy3:14:actual-image-curvature-fourform-grade12-q3-theta18-20100-copy3-longitudinal \
  q4-theta20-30100:12:actual-image-curvature-fourform-grade12-q4-theta20-30100-aux-longitudinal; do
  IFS=: read -r name degree source <<<"$spec"
  case "$degree" in 18) exe="$g18";; 16) exe="$g16";; 14) exe="$g14";; 12) exe="$g12";; *) exit 2;; esac
  input="docs/11d-offshell-work/P06/$source.bin"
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
  mutant="docs/11d-offshell-work/P06/$source-mutant.bin"
  "$exe" "$pbw" "$b8" "$mutant" "$run/$name-mutation.json" \
    "$run/$name-mutation.bin" >"$run/$name-mutation.log" 2>&1
done
echo "finished $(date -u +%FT%TZ)" >&2
