#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
for tracker in prime-power257.pid full-prime-power257.pid resident-control.pid; do
    p=$(cat "$tracker")
    while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 8; done
done
jq -e '.digits_verified==32' "$b/prime-power-001/prime-power-status.json" >/dev/null
for d in 2 3; do jq -e '.full_literal_residuals_zero and .row_count==621944' "$b/full-power-$d/full-power-cuda.json" >/dev/null; done
for n in H21 H23; do
    jq -e '.byte_identical_compact_solution and .full_original_rows_verified' "$b/resident-control/$n/resident-control.json" >/dev/null
done
capacity() {
  until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $1 ]]; do sleep 8; done
}
command=(python3 -u kit/lift_frozen_flat_degree4_prime_power.py anchor "$d3/signed" "$d3/mod257" signed mod257-wide
    "$b/common-pivots.json" "$b/gaussian" "$b/exact-pivot-operator" "$b/root-factors" literal-sample/geometry/source-keys.u32)
gpu=(--resident "$b/root-factors/compact-resident" --resident-names H23 H21)
capacity 9000
"${command[@]}" "$b/paired-cpu" --digits 36 --resume-from "$b/prime-power-001"
capacity 9600
"${command[@]}" "$b/paired-gpu" --digits 36 --resume-from "$b/prime-power-001" "${gpu[@]}"
python3 - "$b" <<'PY'
import json
from pathlib import Path
import sys
p=Path(sys.argv[1])
a,c=(json.loads((p/k/'prime-power-status.json').read_text()) for k in ('paired-cpu','paired-gpu'))
assert a['digits_verified']==c['digits_verified']==36
assert [v['sha256'] for v in a['digits']]==[v['sha256'] for v in c['digits']]
assert c['gpu_resident_compact_roots']==['H23','H21']
r=dict(start=32,end=36,byte_identical_digits=True,
       matched_digit_sha256=[v['sha256'] for v in a['digits'][32:]],
       cpu_wall_seconds=[v['wall_seconds'] for v in a['digits'][32:]],
       gpu_wall_seconds=[v['wall_seconds'] for v in c['digits'][32:]])
(p/'resident-digit-parity.json').write_text(json.dumps(r,indent=2)+'\n')
print(r,flush=True)
PY
capacity 9600
g28=$(cat group28-progress-log)
out="$b/prime-power-448"
mkdir -p "$out"
"${command[@]}" "$out" --digits 448 --resume-from "$b/paired-gpu" "${gpu[@]}" &
owner=$!
while s=$(ps -p "$owner" -o stat=) && [[ -n $s && $s != Z* ]]; do
    words=$(tail -1 "$g28" | jq -r '.group_progress.words_completed // 0' || true)
    if [[ $words =~ ^[0-9]+$ && $words -ge 710 ]]; then
        touch "$out/stop-after-digit"
        break
    fi
    sleep 12
done
wait "$owner"
