#!/usr/bin/env bash
# Read-only rank observer. The only publications are new reports and links to
# immutable completed projected shards in the observer's own output tree.
set -euo pipefail
if [[ $# != 7 && $# != 8 ]]; then
    echo "usage: $0 PROJECTED FULL CANONICAL G28 G30 PRUNING OUTPUT [COMPACT]" >&2
    exit 2
fi
projected=$1 full=$2 canonical=$3 g28=$4 g30=$5 pruning=$6 out=$7
compact=${8:-}
g29=$canonical/native-full-g29.uG6386En
prior=$canonical/covariant-publication-join-v2
refs=/dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 LC_ALL=C
cd "$projected"
mkdir -p "$out"/{pruned,rank}
cal=$pruning/pruned-calibration-three-tranches.json
verifier=seal_canonical_leading_full_rank_v3.py
compact_args=()
if [[ -n $compact ]]; then
    verifier=seal_canonical_leading_full_rank_v4.py
    compact_cal=$compact/compact-resident-full-g36.json
    until [[ -s $compact_cal && -d $compact/compact-tail-candidate ]]; do
        s=$(ps -p "$(cat "$compact/compact-resident-tail.pid")" -o stat=) && [[ -n $s && $s != Z* ]] || exit 3
        sleep 15
    done
    compact_args=(--compact-shards "$compact/compact-tail-candidate" --compact-canary "$compact_cal")
fi
previous=''
terminal() {
    [[ -f $1 ]] && jq -e '.event=="terminal" and .state=="succeeded"' "$1" >/dev/null 2>&1
}
adopt() {
    local f=$1 name
    name=$(basename "$f")
    if [[ ! -f $out/pruned/$name ]]; then
        test -f "${f%.json}.rows"
        [[ -f $out/pruned/${name%.json}.rows ]] || ln "${f%.json}.rows" "$out/pruned/"
        ln "$f" "$out/pruned/"
    fi
}
while true; do
    args=()
    if [[ -s $cal ]]; then
        for f in "$pruning"/pruned36{,-wide}/leading-g36-w*.json \
                 "$pruning"/pruned31/leading-g31-w*.json; do
            [[ -f $f ]] || continue
            adopt "$f"
        done
        args=(--pruned-shards "$out/pruned" --reciprocal-ledger "$pruning/pair-support-three-tranches" --pruning-canary "$cal")
    fi
    fingerprint=$(
        for base in "$canonical" "$g28" "$g29" "$g30"; do
            for f in "$base"/probe-output/jobs/p3-g??-mp012/status.json; do
                [[ $f =~ p3-g(2[7-9]|3[0-9]|4[0-3])-mp012/status.json$ ]] || continue
                if terminal "$f"; then printf '%s\n' "$f"; fi
            done
        done
        for base in complete-rows "$full/complete-rows" "$out/pruned"; do
            for f in "$base"/leading-g*-w*.json; do
                if [[ -f $f ]]; then printf '%s\n' "$f"; fi
            done
        done
        if [[ -s $cal ]]; then sha256sum "$cal"; fi
        if [[ -n $compact ]]; then
            sha256sum "$compact_cal"
            for f in "$compact"/compact-tail-candidate/leading-g*-w*.json; do
                if [[ -f $f ]]; then printf '%s\n' "$f"; fi
            done
        fi
    )
    if [[ $fingerprint != "$previous" ]]; then
        target="$out/rank/projected-$(date -u +%Y%m%dT%H%M%SZ).json"
        python3 -u "$verifier" "$canonical/publication-overlay" "$canonical" \
            "$refs" "$prior/covariant-prefix-0-26-plus-native-29.json" "$full/calibration.json" complete-rows \
            "$prior/rank-published" "$target" \
            --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
            --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
            --isolated "28:$g28" --isolated "29:$g29" --isolated "30:$g30" \
            --partial --pairs 0 1 20 --full-shards "$full/complete-rows" \
            --projection-canary calibration-32.json "${args[@]}" "${compact_args[@]}"
        jq -c '{covered:(.covered_ordinals|length),ranks:(.rank_checks|map_values(.exact_finite_field_rank)),exact_zero_canonical_joint_kernel}' "$target"
        previous=$fingerprint
        if jq -e '.exact_zero_canonical_joint_kernel' "$target" >/dev/null; then exit 0; fi
    fi
    sleep 25
done
