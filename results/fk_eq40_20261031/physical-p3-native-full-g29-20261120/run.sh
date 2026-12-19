#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname -- "$0")"
readonly root="$PWD" q=/mnt/data/fk-resume-20261119.d84iRB
[[ "$root" = "$q"/native-full-g29.* ]]
readonly binary="$HOME/adynkra-runs/primal-p3-native-g22.XpDqIM/adinkra-codespace"
readonly maps="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
readonly manifest="$q/probe-output/p3-production-manifest.json"
date -u +%FT%TZ > started_utc
printf '%s  %s\n' 9ab76d446496767e4c40dc31419904ce7f0e6bd0f25f08944ac19017381fa366 "$binary" > binary.sha256
sha256sum -c binary.sha256
test ! -e "$q/probe-output/jobs/p3-g29-mp012/status.json"
test ! -e "$q/publication-overlay/probe-output/jobs/p3-g29-mp012/status.json"
test -d "$maps"
test -e /proc/39315/exe
jq -e '[.jobs[] | select(.group_index==29)|.global_ordinals]==[[47],[47],[47]]' "$manifest"
mkdir probe-output
cp -- "$manifest" probe-output/p3-production-manifest.json
sha256sum probe-output/p3-production-manifest.json > manifest.sha256
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
rc=0
"$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker 29 "$maps" "$root/probe-output" 0 21474836480 >worker.log 2>&1 &
pid=$!
printf '%s\n' "$pid" > worker.pid
wait "$pid" || rc=$?
printf '%s\n' "$rc" > worker.exit
test "$rc" -eq 0
sha256sum -c manifest.sha256
python3 audit_canonical_primal_p3_publication.py "$root" 29 47 > publication.json.tmp
mv publication.json.tmp publication.json
sha256sum publication.json > publication.sha256
date -u +%FT%TZ > finished_utc
