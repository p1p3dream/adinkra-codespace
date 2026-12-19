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
run 36 4831838208 6600 compact36
b=pruned36
if [[ -f "$prior/pruned36-wide/leading-g36-w00000-00483.json" ]]; then b=pruned36-wide; fi
(
 cd "$p"
 python3 -u verify_canonical_compact_resident_replay.py "$r/compact-resident-full-g36.json" \
   --pair "$prior/$b/leading-g36-w00000-00483.json" "$r/compact36/leading-g36-w00000-00483.json"
)
echo "$(date -u +%FT%TZ) complete group 36 compact parity verified"
mkdir -p compact-tail-candidate
exists() {
    local n=$1 stat="$q/probe-output/jobs/p3-g$1-mp012/status.json"
    compgen -G "$p/complete-rows/leading-g$n-w*.json" >/dev/null ||
    compgen -G "/mnt/data/fk-p3-canonical-resident-leading.pO3VVJuN/complete-rows/leading-g$n-w*.json" >/dev/null ||
    { [[ -f $stat ]] && jq -e '.event=="terminal" and .state=="succeeded"' "$stat" >/dev/null; }
}
for n in 32 33 34 35 41 37 39 40 42 43; do
    if exists "$n"; then continue; fi
    out=compact-tail-g$n
    if ! run "$n" 4831838208 6600 "$out"; then
        if ! grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' "$out.log"; then exit 4; fi
        out=compact-tail-wide-g$n
        if ! run "$n" 8053063680 10100 "$out"; then
            if ! grep -Eq 'persistent sparse workspace exceeds configured hard cap|insufficient CUDA memory for persistent sparse workspace' "$out.log"; then exit 5; fi
            echo "$(date -u +%FT%TZ) compact resident group $n deferred by workspace limit"
            continue
        fi
    fi
    f=("$out"/leading-g"$n"-w*.json)
    [[ ${#f[@]} = 1 ]] && jq -e '.word_end_exclusive==.word_count_total and .compact_resident_leading_hook' "${f[0]}" >/dev/null
    ln "${f[0]%.json}.rows" compact-tail-candidate/
    ln "${f[0]}" compact-tail-candidate/
    echo "$(date -u +%FT%TZ) compact resident group $n candidate persisted"
done
