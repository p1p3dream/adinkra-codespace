#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while [ ! -f build-fk-ready ] || [ ! -f selftest.finished ]; do
  if [ ! -f build-fk-ready ] && ! kill -0 "$(cat build-fk-2.pid)" 2>/dev/null; then exit 5; fi
  if [ ! -f selftest.finished ] && ! kill -0 "$(cat selftest-2.pid)" 2>/dev/null; then exit 6; fi
  sleep 3
done
base=$HOME/adynkra-runs
bin=$PWD/target/release/adinkra-codespace
maps=$base/second-momentum-full-maps-composite-20260824
export LC_ALL=C ADYNKRA_GPU_CACHE_PREPARED_PBW=1
sha256sum "$bin" cuda/fk_cubic_hook_stream.cu cuda/fk_quadratic_hook_kernel.cuh selftest.cu > benchmark-inputs.sha256
date -u +%FT%TZ > benchmark-started_utc
for flavor in A1 B1 B2 A2; do
  case "$flavor" in A*) sparse=0 ;; B*) sparse=1 ;; esac
  ADYNKRA_GPU_SPARSE_LEADING_HOOK="$sparse" nice -n 12 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 21 "$maps" "bench-$flavor" 100:112 0 10737418240 >"bench-$flavor.log" 2>&1
  cmp bench-A1/*.rows "bench-$flavor"/*.rows
  cmp "$base"/physical-x5-batch-abba.LVLNcq/A1/*.rows "bench-$flavor"/*.rows
  jq -e --slurpfile base "bench-A1/leading-g21-w00100-00112.json" '
    .source_sha256_by_lane==$base[0].source_sha256_by_lane and
    .raw_terms_by_lane==$base[0].raw_terms_by_lane and
    .rows_sha256==$base[0].rows_sha256 and
    .plan_sha256==$base[0].plan_sha256 and
    .physical_x5_readout_sha256==$base[0].physical_x5_readout_sha256
  ' "bench-$flavor"/leading-g21-w00100-00112.json
done
ADYNKRA_GPU_SPARSE_LEADING_HOOK=1 nice -n 12 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 3 "$maps" bench-full-g03 all 0 6442450944 >bench-full-g03.log 2>&1
ref="$base/physical-x5-leading.BglwtC/replay/leading-g03-w00000-00140"
cmp "$ref.rows" bench-full-g03/*.rows
jq -e --slurpfile base "$ref.json" '
  .source_sha256_by_lane==$base[0].source_sha256_by_lane and
  .raw_terms_by_lane==$base[0].raw_terms_by_lane and
  .rows_sha256==$base[0].rows_sha256 and
  .plan_sha256==$base[0].plan_sha256 and
  .physical_x5_readout_sha256==$base[0].physical_x5_readout_sha256
' bench-full-g03/leading-g03-w00000-00140.json
date -u +%FT%TZ > benchmark-finished_utc
