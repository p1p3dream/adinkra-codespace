#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for phase in build selftest; do
  while [ ! -f "$phase.ready" ] && [ ! -f "$phase-ready" ]; do
    if ! kill -0 "$(cat "$phase.pid")" 2>/dev/null; then echo "prerequisite failed: $phase"; exit 1; fi
    sleep 2
  done
done
base=$HOME/adynkra-runs
ref=$base/physical-x5-highest.TSn8VJ
bin=$PWD/target/release/adinkra-codespace
maps=$base/second-momentum-full-maps-composite-20260824
sha256sum "$bin" cuda/fk*hook* src/p3_weyl_stream.rs selftest.cu >joint-inputs.sha256
date -u +%FT%TZ > joint-started_utc
export LC_ALL=C ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
for selection in B3 A3 B2 B6; do
  group=${selection:1}
  case "$selection" in A*) use=0 ;; B*) use=1 ;; esac
  ADYNKRA_GPU_RESIDENT_LEADING_HOOK="$use" ADYNKRA_GPU_RESIDENT_CUBIC_HOOK="$use" \
    nice -n 16 "$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-stream "$group" "$maps" "$selection" all 0 4294967296 >"$selection.log" 2>&1
  case "$group" in 2) root=$ref/pilot ;; 3) root=$ref/production ;; 6) root=$ref/production-cached ;; esac
  for symbol in leading cubic; do
    candidate=$(printf '%s/%s/%s-g%02d-w*.json' "$selection" "$symbol" "$symbol" "$group")
    candidate=$(compgen -G "$candidate")
    reference=$root/$symbol/${candidate##*/}
    cmp "${candidate%.json}.rows" "${reference%.json}.rows"
    jq -e --slurpfile ref "$reference" '
      .rows_sha256==$ref[0].rows_sha256 and .raw_terms_by_lane==$ref[0].raw_terms_by_lane and
      .source_sha256_by_lane==$ref[0].source_sha256_by_lane and .source_pbw_plan_sha256==$ref[0].source_pbw_plan_sha256 and
      .source_group_sha256==$ref[0].source_group_sha256 and .plan_sha256==$ref[0].plan_sha256 and
      .physical_x5_readout_sha256==$ref[0].physical_x5_readout_sha256
    ' "$candidate"
  done
  date -u +%FT%TZ > "$selection.ready"
done
date -u +%FT%TZ > joint-finished_utc
