#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run=docs/11d-offshell-work/P06/curvature-fourform-grade8-full47-assembly-v1
manifest=docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json
preflight=docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade8-full47-i64-preflight-v2.json
source=cuda/p06_curvature_fourform_longitudinal_membership_grade8_assembly_preflight_v1.cu
pbw=results/primitive_scalar_pbw_v2/device.json.bin
b8=results/momentum_quartic_scalar_spectrum_v1/device.json.bin
mkdir -p "$run"
python3 - "$manifest" "$preflight" "$source" <<'PY'
import hashlib,json,sys
from pathlib import Path
m,p=[json.load(open(path)) for path in sys.argv[1:3]]
assert m['passed'] and p['passed'] and len(m['entries'])==len(p['entries'])==47
assert p['max_membership_bound'] < (1<<63)
source=Path(sys.argv[3]).read_text()
assert 'image<<<65536,128>>>' not in source
assert 'p06-grade8-assembly-only-preflight-v1' in source
for i,e in enumerate(m['entries']):
    assert e['payload_sha256']==p['entries'][i]['payload_sha256']
    assert hashlib.sha256(Path(e['payload']).read_bytes()).hexdigest()==e['payload_sha256']
print('all47 remote input hashes and signed-64-bit preflight passed',flush=True)
PY
for degree in 2 4 6 8 10 12 14 16 18 20 22; do
  exe="$run/grade${degree}.exe"
  if [[ ! -x "$exe" ]]; then
    echo "compile grade${degree} $(date -u +%FT%TZ)" >&2
    nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE="$degree" -DP06_LONGITUDINAL=1 "$source" -o "$exe"
  fi
done
while IFS=$'\t' read -r index degree payload; do
  exe="$run/grade${degree}.exe"
  base="$run/column${index}"
  echo "column${index} assemble $(date -u +%FT%TZ)" >&2
  "$exe" "$pbw" "$b8" "$payload" "$base-normal.json" "$base-unused.bin" >"$base-normal.log" 2>&1
  "$exe" "$pbw" "$b8" "$payload" "$base-replay.json" "$base-unused.bin" >"$base-replay.log" 2>&1
  cmp "$base-normal.json" "$base-replay.json"
  if [[ "$index" == 11 ]]; then
    for mode in memcheck synccheck; do
      compute-sanitizer --tool "$mode" --error-exitcode 77 "$exe" "$pbw" "$b8" "$payload" "$base-$mode.json" "$base-unused.bin" >"$base-$mode.log" 2>&1
      grep -q 'ERROR SUMMARY: 0 errors' "$base-$mode.log"
      cmp "$base-normal.json" "$base-$mode.json"
    done
  fi
  echo "column${index} complete $(date -u +%FT%TZ)" >&2
done < <(python3 - "$manifest" <<'PY'
import json,sys
for i,e in enumerate(json.load(open(sys.argv[1]))['entries']):
 print(f"{i:02d}\t{e['formal_degree']}\t{e['payload']}")
PY
)
echo "all47 assembly-only run complete $(date -u +%FT%TZ)" >&2
