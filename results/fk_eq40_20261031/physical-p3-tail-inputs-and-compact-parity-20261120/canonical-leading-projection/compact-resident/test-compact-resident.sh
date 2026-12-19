#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 LC_ALL=C
r=$PWD
p=/mnt/data/fk-p3-project-leading.Z56jiCx2
old=/mnt/data/fk-p3-pair-support.0erdtbql
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
while [[ ! -s resident-canary.sha256 ]]; do
    s=$(ps -p "$(cat compile-private.pid)" -o stat=) && [[ -n $s && $s != Z* ]] || exit 2
    sleep 3
done
sha256sum -c resident-canary.sha256
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 1700 ]]; do sleep 5; done
./resident-canary >resident-canary.json
for check in memcheck synccheck; do
    /usr/local/cuda/bin/compute-sanitizer --tool "$check" --error-exitcode 8 ./resident-canary >"resident-$check.log" 2>&1
    grep -q 'ERROR SUMMARY: 0 errors' "resident-$check.log"
done
while [[ ! -s built.sha256 ]]; do
    s=$(ps -p "$(cat compile-private.pid)" -o stat=) && [[ -n $s && $s != Z* ]] || exit 3
    sleep 3
done
sha256sum -c built.sha256
sha256sum -c "$p/late-bank.sha256"
export ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
run() {
    local mode=$1 group=$2 range=$3 out=$4
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 6500 ]]; do sleep 5; done
    echo "$(date -u +%FT%TZ) compact=$mode group=$group"
    ADYNKRA_GPU_COMPACT_RESIDENT_LEADING="$mode" target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$group" "$maps" "$out" "$range" 0 4831838208 >"$out.log" 2>&1
}
run 0 32 0:2 off32
run 1 32 0:2 on32
run 1 0 all on0
run 0 0 all off0
cd "$p"
python3 -u verify_canonical_compact_resident_replay.py "$r/compact-resident-controls.json" \
    --pair "$r/off32/leading-g32-w00000-00002.json" "$r/on32/leading-g32-w00000-00002.json" \
    --pair "$r/off0/leading-g00-w00000-00006.json" "$r/on0/leading-g00-w00000-00006.json"
