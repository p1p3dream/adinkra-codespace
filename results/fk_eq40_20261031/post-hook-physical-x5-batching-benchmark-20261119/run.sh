#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$HOME/adynkra-runs
bin=$base/physical-x5-leading.BglwtC/target/release/adinkra-codespace
maps=$base/second-momentum-full-maps-composite-20260824
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1
sha256sum "$bin" > binary.sha256
date -u +%FT%TZ > started_utc
for flavor in A1 B1 B2 A2; do
  case "$flavor" in
    A*) raw=131072; union=262144; download=262144 ;;
    B*) raw=524288; union=1048576; download=1048576 ;;
  esac
  env ADYNKRA_GPU_GROUP_RAW_BATCH_TERMS="$raw" ADYNKRA_GPU_GROUP_UNION_KEYS="$union" ADYNKRA_GPU_GROUP_DOWNLOAD_TERMS="$download" nice -n 10 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 21 "$maps" "$flavor" 100:112 0 10737418240 >"$flavor.log" 2>&1
  cmp A1/*.rows "$flavor"/*.rows
done
date -u +%FT%TZ > finished_utc
