#!/usr/bin/env bash
# Validate the native terminal group with the original binary before any install.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-g28-handoff.* && $# == 4 ]]
readonly base="$1" native="$2" maps="$3" owner="$4"
readonly canonical="$base/probe-output"
readonly binary_sha=1384b3e69c05bffc3838e4a1755d722e5e1d182e0b1446458c4436f3e6474d18
[[ "$base" == /mnt/data/fk-resume-* && "$native" == /mnt/data/fk-p3-g28-native-full.* ]]
[[ "$owner" =~ ^[0-9]+$ ]]
test -d "$maps"
printf '%s  %s\n' "$binary_sha" "/proc/$owner/exe" | sha256sum -c -
cp -- "/proc/$owner/exe" legacy-adoption
printf '%s  %s\n' "$binary_sha" legacy-adoption | sha256sum -c -
readonly predecessor="$(cat "$native/control.pid")"
while [[ ! -s "$native/publication.sha256" ]]; do
    stat=$(ps -p "$predecessor" -o stat= || true)
    if [[ -z "$stat" || "$stat" == Z* ]]; then
        test -s "$native/publication.sha256" && break
        echo "native group-28 controller ended without publication" >&2
        exit 2
    fi
    sleep 2
done
test "$(cat "$native/worker.exit")" -eq 0
(cd "$native"; sha256sum -c publication.sha256)
jq -e '.group==28 and .completed_words==752 and
       (.independent_cubic_artifact_records|length)==9' "$native/publication.json" >/dev/null
python3 stage_completed_primal_p3_adoption.py \
    "$native" "$canonical/p3-production-manifest.json" "$PWD/adoption" 28 > stage.json
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=0 ADYNKRA_P3_COMPACT_LEADING=0
export ADYNKRA_P3_FAST_RAW_ACCOUNTING=0 ADYNKRA_P3_GPU_I128_PACK=0
"$PWD/legacy-adoption" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 28 "$maps" \
    "$PWD/adoption" 0 21474836480 > adoption.log 2>&1
python3 stage_completed_primal_p3_adoption.py "$native" "$canonical/p3-production-manifest.json" \
    "$PWD/adoption" 28 --verify-adoption > canary.json
python3 install_verified_p3_future_adoption.py "$canonical" "$native" "$PWD/canary.json" \
    "$binary_sha" --owner "$owner" --current-group 27 --future-group 28 --allow-immediate-next > installed.json.tmp
mv installed.json.tmp installed.json
sha256sum stage.json canary.json installed.json > handoff.sha256
