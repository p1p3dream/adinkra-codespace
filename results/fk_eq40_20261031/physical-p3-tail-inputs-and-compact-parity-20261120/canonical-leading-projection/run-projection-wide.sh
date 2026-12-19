#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 LC_ALL=C
p=$(cat build-private.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 6; done
sha256sum -c built.sha256
full=/mnt/data/fk-p3-canonical-resident-leading.pO3VVJuN
q=/mnt/data/fk-resume-20261119.d84iRB
g28=/mnt/data/fk-p3-g28-native-full.4cr2AB8b
g29=$q/native-full-g29.uG6386En
g30=/mnt/data/fk-p3-g30-compact-full.lZOwMx5B
a=$q/covariant-publication-join-v2
refs=/dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref
cp "$full/late-bank.sha256" .
sha256sum -c late-bank.sha256
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
export ADYNKRA_GPU_CANONICAL_LEADING_PAIRS=0,1,20 ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1
export ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
run() {
    local n="$1" range="$2" out="$3" log="$4"
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 10100 ]]; do sleep 8; done
    target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$n" "$maps" \
      "$out" "$range" 0 8053063680 > "$log" 2>&1
}
jq -e '.selected_rows_byte_identical and .source_transcript_unchanged' calibration-0.json >/dev/null
jq -e '.selected_rows_byte_identical and .source_transcript_unchanged and .projected_wall_ms<0.80*.full_wall_ms' calibration-32.json >/dev/null
mkdir -p complete-rows
succeeded() {
    local f="$1/probe-output/jobs/p3-g$2-mp012/status.json"
    [[ -f "$f" ]] && jq -e '.event=="terminal" and .state=="succeeded"' "$f" >/dev/null 2>&1
}
# Deliberately opposite the broad leading-only producer. Do not redo
# groups with any authenticated complete source available.
for n in 31 32 33 34 35 36 37 38 39 40 41 42 43 30 28 27; do
    if succeeded "$q" "$n"; then continue; fi
    if [[ $n == 28 ]] && succeeded "$g28" "$n"; then continue; fi
    if [[ $n == 30 ]] && succeeded "$g30" "$n"; then continue; fi
    if compgen -G "$full/complete-rows/leading-g$n-w*.json" >/dev/null; then continue; fi
    echo "$(date -u +%FT%TZ) starting projected leading group $n"
    run "$n" all complete-rows "leading-$n.log"
    echo "$(date -u +%FT%TZ) completed projected leading group $n"
done
python3 -u seal_canonical_leading_full_rank.py "$q/publication-overlay" "$q" "$refs" \
    "$a/covariant-prefix-0-26-plus-native-29.json" "$full/calibration.json" complete-rows \
    "$a/rank-published" pair-projected-full-rank.json \
    --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
    --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
    --isolated "28:$g28" --isolated "29:$g29" --isolated "30:$g30" \
    --pairs 0 1 20 --full-shards "$full/complete-rows" --projection-canary calibration-32.json
