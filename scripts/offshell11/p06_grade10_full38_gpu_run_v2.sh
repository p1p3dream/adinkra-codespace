#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run="docs/11d-offshell-work/P06/curvature-fourform-grade10-full38-stream-v1"
manifest="docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json"
source="cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu"
pbw="results/primitive_scalar_pbw_v2/device.json.bin"
b8="results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
mkdir -p "$run"
for degree in 2 4 6 8 10 12 14 16 18 20; do
  exe="$run/grade${degree}.exe"
  if [[ ! -x "$exe" ]]; then
    echo "compile grade${degree} $(date -u +%FT%TZ)" >&2
    nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE="$degree" -DP06_LONGITUDINAL=1 \
      "$source" -o "$exe"
  fi
done
python3 - "$manifest" <<'PY'
import hashlib,json,sys
from pathlib import Path
x=json.load(open(sys.argv[1]))
assert x['passed'] and x['columns']==38
for e in x['ordered_columns']:
 for key,hashkey in [('payload','payload_sha256'),('mutant','mutant_sha256')]:
  assert hashlib.sha256(Path(e[key]).read_bytes()).hexdigest()==e[hashkey]
print('remote input hashes passed 76')
PY
while IFS=$'\t' read -r index degree payload mutant; do
  base="$run/column${index}"
  exe="$run/grade${degree}.exe"
  if [[ "$index" == 00 ]]; then
    for mode in replay memcheck synccheck; do
      cmp "$base-normal.bin" "$base-$mode.bin"
      cmp "$base-normal.json" "$base-$mode.json"
    done
    grep -q 'ERROR SUMMARY: 0 errors' "$base-memcheck.log"
    grep -q 'ERROR SUMMARY: 0 errors' "$base-synccheck.log"
    cp "$base-mutation-v2.json" "$base-mutation.json"
    cp "$base-mutation-v2.bin" "$base-mutation.bin"
    cp "$base-mutation-v2.log" "$base-mutation.log"
    ! cmp -s "$base-normal.bin" "$base-mutation.bin"
    sha256sum "$base-normal.bin" "$base-mutation.bin" >"$base.complete"
    echo "column${index} four-mode checkpoint validated, v2 mutation reused $(date -u +%FT%TZ)" >&2
    continue
  fi
  for mode in normal replay memcheck synccheck; do
    echo "column${index} grade${degree} ${mode} $(date -u +%FT%TZ)" >&2
    output="$base-$mode"
    if [[ "$mode" == memcheck || "$mode" == synccheck ]]; then
      compute-sanitizer --tool "$mode" --error-exitcode 77 \
        "$exe" "$pbw" "$b8" "$payload" "$output.json" "$output.bin" >"$output.log" 2>&1
      grep -q 'ERROR SUMMARY: 0 errors' "$output.log"
    else
      "$exe" "$pbw" "$b8" "$payload" "$output.json" "$output.bin" >"$output.log" 2>&1
    fi
    if [[ "$mode" != normal ]]; then
      cmp "$base-normal.bin" "$output.bin"
      cmp "$base-normal.json" "$output.json"
    fi
  done
  echo "column${index} grade${degree} mutation $(date -u +%FT%TZ)" >&2
  "$exe" "$pbw" "$b8" "$mutant" "$base-mutation.json" "$base-mutation.bin" >"$base-mutation.log" 2>&1
  if cmp -s "$base-normal.bin" "$base-mutation.bin"; then
    echo "mutation did not change column${index}" >&2
    exit 1
  fi
  sha256sum "$base-normal.bin" "$base-mutation.bin" >"$base.complete"
  echo "column${index} complete $(date -u +%FT%TZ)" >&2
done < <(python3 - "$manifest" <<'PY'
import json,sys
x=json.load(open(sys.argv[1]))
for e in x['ordered_columns']:
 print(f"{e['index']:02d}\t{e['formal_degree']}\t{e['payload']}\t{e['mutant']}")
PY
)
echo "full38 GPU stream finished $(date -u +%FT%TZ)" >&2
