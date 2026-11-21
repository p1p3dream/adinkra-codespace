#!/usr/bin/env bash
# Rebuild the selected matrices from authenticated rows after all columns publish.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-projected-77-export.* && $# == 9 ]]
readonly p="$1" full="$2" canon="$3" g28="$4" g30="$5"
readonly prune="$6" compact="$7" projector_pid="$8" rank_pid="$9"
readonly previous="$canon/covariant-publication-join-v2"
readonly g29="$canon/native-full-g29.uG6386En"
readonly refs=/dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref
readonly watch="$p/compact-rank-observer"
export LC_ALL=C OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
alive() {
    local x
    x=$(ps -p "$1" -o stat= || true)
    [[ -n "$x" && "$x" != Z* && "$x" != X* ]]
}
while true; do
    reference=""
    for f in "$watch"/rank/projected-*.json; do
        [[ -s "$f" ]] || continue
        if jq -e '(.covered_ordinals|length)==77' "$f" >/dev/null 2>&1; then reference=$f; fi
    done
    [[ -z "$reference" ]] || break
    if ! alive "$projector_pid" && ! alive "$rank_pid"; then
        echo "The two pinned observers ended without a 77-column projection" >&2
        exit 2
    fi
    if ! alive "$projector_pid" && [[ ! -s "$compact/compact-tail-candidate/leading-g30-w00000-00752.json" ]]; then
        if ! jq -e '.event=="terminal" and .state=="succeeded"' \
            "$g30/probe-output/jobs/p3-g30-mp012/status.json" >/dev/null; then
            echo "The group-30 projector ended without a complete shard" >&2
            exit 3
        fi
    fi
    sleep 10
done
cp -- "$reference" authenticated-live-rank.json
python3 -u seal_canonical_leading_full_rank.py "$canon/publication-overlay" "$canon" \
    "$refs" "$previous/covariant-prefix-0-26-plus-native-29.json" "$full/calibration.json" \
    "$p/complete-rows" "$previous/rank-published" rank-replayed.json \
    --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
    --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
    --isolated "28:$g28" --isolated "29:$g29" --isolated "30:$g30" \
    --pairs 0 1 20 --full-shards "$full/complete-rows" --projection-canary "$p/calibration-32.json" \
    --pruned-shards "$watch/pruned" --reciprocal-ledger "$prune/pair-support-three-tranches" \
    --pruning-canary "$prune/pruned-calibration-three-tranches.json" \
    --compact-shards "$compact/compact-tail-candidate" \
    --compact-canary "$compact/compact-resident-full-g36.json" --matrix-output matrices
cmp <(jq -S '.rank_checks' authenticated-live-rank.json) <(jq -S '.rank_checks' rank-replayed.json)
python3 -u verify_canonical_77_projected_certificate.py rank-replayed.json matrices independent-prime-check.json
sha256sum authenticated-live-rank.json rank-replayed.json independent-prime-check.json matrices/*.rows > publication.sha256
