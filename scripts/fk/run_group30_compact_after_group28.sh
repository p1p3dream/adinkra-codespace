#!/usr/bin/env bash
# Reserve a private missing group without adding a third heavy GPU producer.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p3-g30-compact-full.* ]]
readonly canonical="$1" previous="$2" tested="$3" maps="$4"
[[ "$canonical" = /mnt/data/fk-resume-*/probe-output ]]
[[ "$previous" = /mnt/data/fk-p3-g28-native-full.* && "$tested" = /mnt/data/fk-p2-compact-integrated.* ]]
readonly expected_binary=9e37347ef679e4d991161709344b5f998c71296c89ca26a11bdd31b8c1fbfd7e
readonly expected_manifest=69e105d5c01168c871a28d5940037c0f37dba5f86ee50ec428f37ad45c5e61a3
readonly binary="$tested/target/release/adinkra-codespace"
test -d "$maps"
printf '%s  %s\n' "$expected_binary" "$binary" > binary.sha256
printf '%s  %s\n' "$expected_manifest" "$canonical/p3-production-manifest.json" > manifest.sha256
sha256sum -c binary.sha256
sha256sum -c manifest.sha256
(cd "$tested"; sha256sum -c cold-parity.sha256)
(cd "$tested/group27"; sha256sum -c balanced.json.sha256)
(cd "$tested/group23"; sha256sum -c second-group.json.sha256)
jq -e '.all_artifact_and_source_hashes_match == true' "$tested/cold-parity.json"
jq -e '[.jobs[] | select(.group_index==30) | .global_ordinals]==[[48,49,50],[48,49,50],[48,49,50]]' \
    "$canonical/p3-production-manifest.json"
test ! -e "$canonical/jobs/p3-g30-mp012"
readonly pid=$(cat "$previous/worker.pid")
readonly start_ticks=$(awk '{print $22}' "/proc/$pid/stat")
printf '%s %s %s\n' "$(date -u +%FT%TZ)" "$pid" "$start_ticks" > queued-token.txt

while ! test -f "$previous/publication.sha256"; do
    if test -r "/proc/$pid/stat" && [[ "$(awk '{print $22}' "/proc/$pid/stat")" = "$start_ticks" ]] &&
        ps -p "$pid" -o stat= | grep -Evq '^Z'; then
        sleep 30
        continue
    fi
    # A terminal worker exits before the wrapper finishes hashing its files.
    for _ in $(seq 1 24); do
        test ! -f "$previous/worker.exit" || test "$(cat "$previous/worker.exit")" -eq 0
        test ! -f "$previous/publication.sha256" || break
        sleep 5
    done
    test -f "$previous/publication.sha256"
done
test "$(cat "$previous/worker.exit")" -eq 0
(cd "$previous"; sha256sum -c publication.sha256)
jq -e '.group==28 and .completed_words==752 and (.independent_cubic_artifact_records | length)==9' \
    "$previous/publication.json"
test ! -e "$canonical/jobs/p3-g30-mp012"
test "$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')" -ge 13000
df -Pm . | awk 'NR==2{exit !($4>=12288)}'
sha256sum -c binary.sha256
sha256sum -c manifest.sha256
mkdir probe-output
cp -- "$canonical/p3-production-manifest.json" probe-output/p3-production-manifest.json
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_COMPACT_LEADING=1
export ADYNKRA_P3_FAST_RAW_ACCOUNTING=0 ADYNKRA_P3_GPU_I128_PACK=0
date -u +%FT%TZ > started_utc
"$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 30 "$maps" \
    "$PWD/probe-output" 0 12884901888 > worker.log 2>&1 &
owner=$!
echo "$owner" > worker.pid
rc=0
wait "$owner" || rc=$?
echo "$rc" > worker.exit
test "$rc" -eq 0
python3 audit_canonical_primal_p3_publication.py "$PWD" 30 48 49 50 --expected-words 752 > publication.json.tmp
mv publication.json.tmp publication.json
sha256sum publication.json > publication.sha256
date -u +%FT%TZ > finished_utc
