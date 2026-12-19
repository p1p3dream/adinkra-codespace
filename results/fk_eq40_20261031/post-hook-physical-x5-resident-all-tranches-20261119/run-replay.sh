#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while [ ! -f build-ready ]; do
  if ! kill -0 "$(cat build.pid)" 2>/dev/null; then exit 3; fi
  sleep 2
done
base=$HOME/adynkra-runs
ref=$base/physical-x5-highest.TSn8VJ
maps=$base/second-momentum-full-maps-composite-20260824
bin=$PWD/target/release/adinkra-codespace
export LC_ALL=C ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
sha256sum "$bin" cuda/fk_cubic_hook_stream.cu cuda/fk_quadratic_hook_kernel.cuh src/p3_weyl_stream.rs src/eleven_dimensional_second_momentum{_20001_fx,_30001_fx,_full_fx,_gpu}.rs > inputs.sha256
date -u +%FT%TZ > started_utc
for g in 10 11 12 13 32 36 43; do
  until [ "$(nvidia-smi -i 0 --query-gpu=memory.free --format=csv,noheader,nounits)" -ge 4200 ]; do sleep 4; done
  if [ "$g" -lt 32 ]; then
    range=all; pipe="$ref/cubic-residual-g10g11"
    if [ "$g" -ge 12 ]; then pipe="$ref/cubic-residual-g12g13"; fi
  else
    range=0:2; pipe="$PWD/A$g"
    ADYNKRA_GPU_RESIDENT_LEADING_HOOK=0 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=0 \
      nice -n 17 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-stream "$g" "$maps" "$pipe" "$range" 0 4294967296 >"A$g.log" 2>&1
  fi
  ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 ADYNKRA_GPU_RESIDENT_CUBIC_HOOK=1 \
    nice -n 17 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-stream "$g" "$maps" "B$g" "$range" 0 4294967296 >"B$g.log" 2>&1
  for kind in leading cubic; do
    path=$(compgen -G "B$g/$kind/$kind-g*-w*.json"); basepath=$pipe/$kind/${path##*/}
    cmp "${path%.json}.rows" "${basepath%.json}.rows"
    jq -e --slurpfile ref "$basepath" '
      .rows_sha256==$ref[0].rows_sha256 and .raw_terms_by_lane==$ref[0].raw_terms_by_lane and
      .source_sha256_by_lane==$ref[0].source_sha256_by_lane and .source_pbw_plan_sha256==$ref[0].source_pbw_plan_sha256 and
      .source_group_sha256==$ref[0].source_group_sha256 and .plan_sha256==$ref[0].plan_sha256 and
      .physical_x5_readout_sha256==$ref[0].physical_x5_readout_sha256 and .resident_cubic_hook and .resident_leading_hook
    ' "$path"
  done
  date -u +%FT%TZ > "B$g.ready"
done
date -u +%FT%TZ > finished_utc
