#!/usr/bin/env bash
# Replay the production-matched native group-27 snapshot, never the live root.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-word-telemetry.* ]]
readonly reference="$1" map="$2"
readonly binary="$PWD/target/release/adinkra-codespace"
readonly job=jobs/p3-g27-mp012
[[ "$reference" == /mnt/data/fk-p3-g27-native-resume.* ]]
(cd "$reference"; sha256sum -c receipt.sha256)
test -d "$map"
test -x "$binary"
df -Pm . | awk 'NR==2{exit !($4>=12288)}'
free_mib=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
test "$free_mib" -ge 10000
mkdir shadow
cp -a "$reference/snapshot/." shadow/
tee binary.sha256 < <(sha256sum "$binary")
unset ADYNKRA_P3_CANARY_MAX_BATCHES
export LC_ALL=C ADYNKRA_P3_CANARY_MAX_WORDS=2 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
export ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_GPU_I128_PACK=0
"$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 27 "$map" "$PWD/shadow" 0 21474836480 >worker.log 2>&1 &
pid=$!
printf '%s\n' "$pid" > worker.pid
rc=0
wait "$pid" || rc=$?
printf '%s\n' "$rc" > worker.exit
grep -q 'intentional p3 three-prime stop after durable checkpoint' worker.log
python3 verify_p3_word_stage_timings.py "$reference/snapshot" "$reference/fast_native" shadow --group 27 \
    > verified-profile.json.tmp
mv verified-profile.json.tmp verified-profile.json
sha256sum verified-profile.json "shadow/$job/events.jsonl" > profile.sha256
date -u +%FT%TZ > verified_utc
