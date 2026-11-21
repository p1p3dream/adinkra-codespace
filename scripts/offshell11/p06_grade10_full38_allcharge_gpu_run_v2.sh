#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/adinkra-codespace"
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -x 9
run=docs/11d-offshell-work/P06/curvature-fourform-grade10-full38-allcharge-v2
manifest=docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json
source=cuda/p06_curvature_fourform_longitudinal_membership_grade10_allcharge_v2.cu
pbw=results/primitive_scalar_pbw_v2/device.json.bin
b8=results/momentum_quartic_scalar_spectrum_v1/device.json.bin
mkdir -p "$run"
python3 - "$manifest" "$source" <<'PY'
import hashlib,json,sys
from pathlib import Path
x=json.load(open(sys.argv[1]))
assert x['passed'] and x['columns']==38
source=Path(sys.argv[2]).read_text()
assert 'if(abs(charge(states[col]))==6)' not in source
assert 'source all-charge Fhat' in source
for e in x['ordered_columns']:
 for key,hashkey in [('payload','payload_sha256'),('mutant','mutant_sha256')]:
  assert hashlib.sha256(Path(e[key]).read_bytes()).hexdigest()==e[hashkey]
print('all38 input hashes and all-charge CUDA source passed',flush=True)
PY
for degree in 2 4 6 8 10 12 14 16 18 20; do
 exe="$run/grade${degree}.exe"
 if [[ ! -x "$exe" ]]; then
  echo "compile grade${degree} $(date -u +%FT%TZ)" >&2
  nvcc -O3 -std=c++17 -arch=sm_89 -DP06_SOURCE_GRADE="$degree" -DP06_LONGITUDINAL=1 "$source" -o "$exe"
 fi
done
while IFS=$'\t' read -r index degree payload mutant; do
 base="$run/column${index}"
 exe="$run/grade${degree}.exe"
 echo "column${index} all-charge normal $(date -u +%FT%TZ)" >&2
 "$exe" "$pbw" "$b8" "$payload" "$base-normal.json" "$base-normal.bin" >"$base-normal.log" 2>&1
 echo "column${index} all-charge replay $(date -u +%FT%TZ)" >&2
 "$exe" "$pbw" "$b8" "$payload" "$base-replay.json" "$base-replay.bin" >"$base-replay.log" 2>&1
 cmp "$base-normal.bin" "$base-replay.bin"
 cmp "$base-normal.json" "$base-replay.json"
 if [[ "$index" == 00 ]]; then
  for mode in memcheck synccheck; do
   compute-sanitizer --tool "$mode" --error-exitcode 77 "$exe" "$pbw" "$b8" "$payload" "$base-$mode.json" "$base-$mode.bin" >"$base-$mode.log" 2>&1
   grep -q 'ERROR SUMMARY: 0 errors' "$base-$mode.log"
   cmp "$base-normal.bin" "$base-$mode.bin"
   cmp "$base-normal.json" "$base-$mode.json"
  done
  "$exe" "$pbw" "$b8" "$mutant" "$base-mutation.json" "$base-mutation.bin" >"$base-mutation.log" 2>&1
  ! cmp -s "$base-normal.bin" "$base-mutation.bin"
 fi
 echo "column${index} complete $(date -u +%FT%TZ)" >&2
done < <(python3 - "$manifest" <<'PY'
import json,sys
x=json.load(open(sys.argv[1]))
for e in x['ordered_columns']:
 print(f"{e['index']:02d}\t{e['formal_degree']}\t{e['payload']}\t{e['mutant']}")
PY
)
echo "all38 all-charge run complete $(date -u +%FT%TZ)" >&2
