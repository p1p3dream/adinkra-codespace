#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
p=/mnt/data/fk-p3-project-leading.Z56jiCx2
m=/mnt/data/fk-resume-20261119.d84iRB/publication-overlay/probe-output/p3-production-manifest.json
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
here=$PWD
pid=$(cat pair-prune-build-v2.pid)
while s=$(ps -p "$pid" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 3; done
grep -q 'Finished .* profile' pair-prune-build-v2.log
[[ built.sha256 -nt pair-prune-v2.patch ]]
sha256sum -c built.sha256
sha256sum -c pair-support.sha256
export ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
run() {
    local g=$1 range=$2 out=$3 bytes=$4 free=$5
    echo "$(date -u +%FT%TZ) waiting for GPU workspace, group $g"
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $free ]]; do sleep 5; done
    echo "$(date -u +%FT%TZ) start group $g"
    target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$g" "$maps" "$out" "$range" 0 "$bytes" > "$out.log" 2>&1
}
check() {
    (cd "$p"; python3 -u verify_canonical_projected_word_pruning.py "$m" "$here/pair-support" "$@")
}
run 32 0:2 pruned32 4831838208 6400
check "$here/pruned32-receipt.json" --compare "$p/gate32/leading-g32-w00000-00002.json" "$here/pruned32/leading-g32-w00000-00002.json"
if ! run 36 all pruned36 4831838208 6400; then
    grep -E 'cap|workspace' pruned36.log
    run 36 all pruned36-wide 8053063680 10100
    d36=pruned36-wide
else
    d36=pruned36
fi
check "$here/pruned36-receipt.json" --compare "$p/complete-rows/leading-g36-w00000-00483.json" "$here/$d36/leading-g36-w00000-00483.json" --compare "$p/gate32/leading-g32-w00000-00002.json" "$here/pruned32/leading-g32-w00000-00002.json"
run 31 all pruned31 8053063680 10100
echo "$(date -u +%FT%TZ) group 31 candidate rows complete, independent full replay still required"
