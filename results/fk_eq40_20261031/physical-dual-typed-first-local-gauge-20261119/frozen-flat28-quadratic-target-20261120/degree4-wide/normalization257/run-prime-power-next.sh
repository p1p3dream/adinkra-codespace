#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=2
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
f=$b/root-factors
g28=$(cat group28-progress-log)
p=$(cat prime-power-continued.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 10; done
jq -e '.digits_verified==448' "$b/prime-power-448/prime-power-status.json" >/dev/null
jq -e '.full_literal_residuals_zero and .checked_signed_root_rows==5225544 and .literal.typed_total_rows==621944'   "$b/independent-128/checked-quartic-full.json" >/dev/null
capacity() {
  until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $1 ]]; do sleep 8; done
}
command=(python3 -u kit/lift_frozen_flat_degree4_prime_power.py anchor "$d3/signed" "$d3/mod257"   signed mod257-wide "$b/common-pivots.json" "$b/gaussian" "$b/exact-pivot-operator" "$f"   literal-sample/geometry/source-keys.u32)
baseline=(--resident "$f/compact-resident" --resident-names H23 H21)
candidate=(--resident "$f/wavefront-resident" --resident-names H23 H21 --wavefront)
opt=1
for n in H23 H21; do
    capacity 8600
    if ! python3 -u kit/verify_frozen_sparse_wavefront_cuda.py "$f/$n" "$b/resident-control/$n"           "$f/wavefront-resident" "$b/wavefront-control/$n"; then opt=0; break; fi
done
if [[ $opt == 1 ]]; then
    capacity 9800
    if "${command[@]}" "$b/paired-wavefront" --digits 36 --resume-from "$b/prime-power-001" "${candidate[@]}"; then
        if ! python3 - "$b" <<'PY'
import json,sys
from pathlib import Path
d=Path(sys.argv[1])
a,c=(json.loads((d/k/'prime-power-status.json').read_bytes()) for k in ('paired-gpu','paired-wavefront'))
assert a['digits_verified']==c['digits_verified']==36
assert [x['sha256'] for x in a['digits']]==[x['sha256'] for x in c['digits']]
assert set(c['gpu_wavefront_sha256'])=={'H21','H23'}
P=dict(byte_identical_digits=True,start=32,end=36,
       comparable_device_modes=['resident compact only','all sparse and compact'],
       reference_seconds=[x['wall_seconds'] for x in a['digits'][32:]],
       wavefront_seconds=[x['wall_seconds'] for x in c['digits'][32:]])
(d/'wavefront-digit-parity.json').write_text(json.dumps(P,indent=2)+'\n')
print(P,flush=True)
PY
        then opt=0; fi
    else opt=0; fi
fi
capacity 9800
words=$(tail -1 "$g28" | jq -r '.group_progress.words_completed // 752')
if [ "$words" -ge 690 ]; then
    printf 'Group 28 is approaching publication; no new resident job started.\n'
    exit 0
fi
opts=("${baseline[@]}")
if [[ $opt == 1 ]]; then opts=("${candidate[@]}"); fi
out=$b/prime-power-896
mkdir -p "$out"
"${command[@]}" "$out" --digits 896 --resume-from "$b/prime-power-448" "${opts[@]}" &
owner=$!
echo "$owner" > continuation-896-worker.pid
while s=$(ps -p "$owner" -o stat=) && [[ -n $s && $s != Z* ]]; do
    words=$(tail -1 "$g28" | jq -r '.group_progress.words_completed // 0' || true)
    if [[ $words =~ ^[0-9]+$ && $words -ge 710 ]]; then
        touch "$out/stop-after-digit"
        break
    fi
    sleep 10
done
wait "$owner"
