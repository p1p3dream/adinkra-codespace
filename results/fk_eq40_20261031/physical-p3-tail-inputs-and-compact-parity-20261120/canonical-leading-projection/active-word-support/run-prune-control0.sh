#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
r=$PWD
p=/mnt/data/fk-p3-project-leading.Z56jiCx2
q=/mnt/data/fk-resume-20261119.d84iRB
m=$q/publication-overlay/probe-output/p3-production-manifest.json
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
test -f pair-support-control0/pair-support-g00.json
sha256sum -c built.sha256
sha256sum -c pair-support.sha256
sha256sum -c "$p/late-bank.sha256"
mkdir pair-support-three-tranches
for f in pair-support/*.json pair-support-control0/*.json; do ln "$f" pair-support-three-tranches/; done
echo "$(date -u +%FT%TZ) waiting for control 36 and enough headroom for full-tranche control 0"
until [[ -s pruned36-receipt.json && $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 6500 ]]; do
    if ! s=$(ps -p "$(cat pair-prune-checks.pid)" -o stat=) || [[ $s = Z* ]]; then
        [[ -s pruned36-receipt.json ]] || exit 3
    fi
    sleep 5
done
export ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
echo "$(date -u +%FT%TZ) starting full-tranche control 0"
target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream 0 "$maps" pruned0 all 0 4831838208 >pruned0.log 2>&1
d36=pruned36
if [[ -f pruned36-wide/leading-g36-w00000-00483.json ]]; then d36=pruned36-wide; fi
cd "$p"
python3 -u verify_canonical_projected_word_pruning.py "$m" "$r/pair-support-three-tranches" "$r/pruned-calibration-three-tranches.json" \
    --groups 0 {27..43} \
    --compare "$p/gate0/leading-g00-w00000-00006.json" "$r/pruned0/leading-g00-w00000-00006.json" \
    --compare "$p/gate32/leading-g32-w00000-00002.json" "$r/pruned32/leading-g32-w00000-00002.json" \
    --compare "$p/complete-rows/leading-g36-w00000-00483.json" "$r/$d36/leading-g36-w00000-00483.json"
echo "$(date -u +%FT%TZ) exact group 0, 32 and 36 comparisons published"
