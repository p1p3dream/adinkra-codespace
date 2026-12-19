#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
r=$PWD
p=/mnt/data/fk-p3-project-leading.Z56jiCx2
prior=/mnt/data/fk-p3-pair-support.0erdtbql
q=/mnt/data/fk-resume-20261119.d84iRB
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
jq -e '(.replays | length)==2 and all(.replays[]; .checked_algebraic_fields_identical and .kernel_ms[1] < .kernel_ms[0])' compact-resident-controls.json >/dev/null
jq -e '(.matched | length)==3 and all(.matched[]; .rows_byte_identical)' "$prior/pruned-calibration-three-tranches.json" >/dev/null
sha256sum -c built.sha256
sha256sum -c "$p/late-bank.sha256"
export ADYNKRA_GPU_COMPACT_RESIDENT_LEADING=1 ADYNKRA_GPU_PRUNE_CANONICAL_WORDS=1 ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE=1
export ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1 ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20
run() {
    local g=$1 limit=$2 free=$3 out=$4
    echo "$(date -u +%FT%TZ) waiting for group $g GPU workspace"
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge $free ]]; do sleep 5; done
    echo "$(date -u +%FT%TZ) compact resident group $g start"
    target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$g" "$maps" "$out" all 0 "$limit" >"$out.log" 2>&1
}
if run 36 2952790016 3900 compact36-medium; then
    control36=compact36-medium
elif grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' compact36-medium.log; then
    echo "$(date -u +%FT%TZ) medium-cap control needs larger source workspace"
    if run 36 3221225472 4200 compact36-moderate; then
        control36=compact36-moderate
    elif grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' compact36-moderate.log; then
        run 36 4831838208 6600 compact36
        control36=compact36
    else exit 3
    fi
else
    echo "$(date -u +%FT%TZ) stopped on non-capacity failure in compact control"
    exit 3
fi
b=pruned36
if [[ -f "$prior/pruned36-wide/leading-g36-w00000-00483.json" ]]; then b=pruned36-wide; fi
(
 cd "$p"
 python3 -u verify_canonical_compact_resident_replay.py "$r/compact-resident-full-g36.json" \
   --pair "$prior/$b/leading-g36-w00000-00483.json" "$r/$control36/leading-g36-w00000-00483.json"
)
echo "$(date -u +%FT%TZ) complete group 36 compact parity verified"
mkdir -p compact-tail-candidate
exec bash run_canonical_compact_resident_low_tail.sh "$r" "$p" "$prior" "$q" /mnt/data/fk-p3-canonical-resident-leading.pO3VVJuN
