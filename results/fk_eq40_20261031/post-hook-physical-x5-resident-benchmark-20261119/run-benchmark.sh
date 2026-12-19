#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while [ ! -f build-ready ] || [ ! -f selftest.ready ]; do
  for phase in build selftest; do
    case "$phase" in build) ready=build-ready ;; selftest) ready=selftest.ready ;; esac
    if [ ! -f "$ready" ] && ! kill -0 "$(cat "$phase.pid")" 2>/dev/null; then
      echo "prerequisite failed: $phase"; exit 1
    fi
  done
  sleep 3
done
base=$HOME/adynkra-runs
bin=$PWD/target/release/adinkra-codespace
maps=$base/second-momentum-full-maps-composite-20260824
arch=$base/physical-x5-highest.TSn8VJ/production-leading
ref=$base/physical-x5-striped-leading.9O4iMs
export LC_ALL=C ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
sha256sum "$bin" cuda/second_momentum_fx_cuda.cu cuda/fk_cubic_hook_stream.cu cuda/fk_quadratic_hook_kernel.cuh src/eleven_dimensional_second_momentum{_full_fx,_gpu}.rs src/p3_weyl_stream.rs selftest.cu > inputs.sha256
date -u +%FT%TZ > started_utc
check() {
  local old="$1" new="$2"
  cmp "${old%.json}.rows" "${new%.json}.rows"
  jq -e --slurpfile ref "$old" '
    .rows_sha256==$ref[0].rows_sha256 and
    .raw_terms_by_lane==$ref[0].raw_terms_by_lane and
    .source_sha256_by_lane==$ref[0].source_sha256_by_lane and
    .source_pbw_plan_sha256==$ref[0].source_pbw_plan_sha256 and
    .source_group_sha256==$ref[0].source_group_sha256 and
    .physical_x5_readout_sha256==$ref[0].physical_x5_readout_sha256 and
    .plan_sha256==$ref[0].plan_sha256
  ' "$new"
}
for name in A1 B1 B2 A2; do
  case "$name" in A*) resident=0 ;; B*) resident=1 ;; esac
  ADYNKRA_GPU_RESIDENT_LEADING_HOOK="$resident" nice -n 13 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 21 "$maps" "bench-$name" 100:112 0 10737418240 >"bench-$name.log" 2>&1
  check "$ref/bench-B1/leading-g21-w00100-00112.json" "bench-$name/leading-g21-w00100-00112.json"
done
ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 nice -n 13 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 3 "$maps" bench-full-g03 all 0 6442450944 >bench-full-g03.log 2>&1
check "$ref/bench-full-g03/leading-g03-w00000-00140.json" bench-full-g03/leading-g03-w00000-00140.json
date -u +%FT%TZ > finished_slice_utc
# A heavy, entirely closed production group is the full-pipeline witness;
# no outputs of either production process are modified.
ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 nice -n 16 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream 22 "$maps" bench-full-g22 all 0 10737418240 > bench-full-g22.log 2>&1
check "$arch/leading-g22-w00000-00752.json" bench-full-g22/leading-g22-w00000-00752.json
date -u +%FT%TZ > finished_full_utc
