#!/usr/bin/env bash
# Exact native group 28. Never writes to the live canonical root.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p3-g28-native-full.* ]]
readonly canonical="$1" binary="$2" maps="$3" original_pid="$4" manifest_sha="$5"
[[ "$canonical" = /mnt/data/*/probe-output && "$original_pid" = 39315 ]]
readonly manifest="$canonical/p3-production-manifest.json"
[[ ! -e "$canonical/jobs/p3-g28-mp012/status.json" ]]
test -d "/proc/$original_pid"
test -d "$maps"
readonly candidate_sha=9ab76d446496767e4c40dc31419904ce7f0e6bd0f25f08944ac19017381fa366
printf '%s  %s\n' "$candidate_sha" "$binary" > binary.sha256
sha256sum -c binary.sha256
printf '%s  %s\n' "$manifest_sha" "$manifest" > canonical-manifest.sha256
sha256sum -c canonical-manifest.sha256
jq -e '[.jobs[] | select(.group_index==28) | .global_ordinals]==[[44,45,46],[44,45,46],[44,45,46]]' "$manifest"
free_mib=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
test "$free_mib" -ge 12000
df -Pm . | awk 'NR==2{exit !($4>=12288)}'
mkdir probe-output
cp -- "$manifest" probe-output/p3-production-manifest.json
sha256sum probe-output/p3-production-manifest.json > manifest.sha256
date -u +%FT%TZ > started_utc
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
rc=0
"$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 28 "$maps" "$PWD/probe-output" 0 21474836480 > worker.log 2>&1 &
pid=$!
printf '%s\n' "$pid" > worker.pid
wait "$pid" || rc=$?
printf '%s\n' "$rc" > worker.exit
test "$rc" -eq 0
sha256sum -c manifest.sha256
python3 audit_canonical_primal_p3_publication.py "$PWD" 28 44 45 46 --expected-words 752 > publication.json.tmp
mv publication.json.tmp publication.json
sha256sum publication.json > publication.sha256
date -u +%FT%TZ > finished_utc
