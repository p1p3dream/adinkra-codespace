#!/usr/bin/env bash
set -uo pipefail
cd "$(dirname "$0")/../../.."
outdir=results/q2_stage/pa_globality_level16_legacy_exact
master=$outdir/batch_v1.log
status=$outdir/batch_v1.status
: > "$master"
for label in 01002 01010 01100 02000 20002 20010 20100 30000; do
  input=results/q1_exterior/${label}_device_matrix_v2.bin
  output=$outdir/${label}.kernel.bin
  log=$outdir/${label}.log
  if [[ -s "${output}.exact.bin" ]]; then
    echo "SKIP $label $(date -Is)" | tee -a "$master"
    continue
  fi
  echo "BEGIN $label $(date -Is)" | tee -a "$master"
  /tmp/pa_level16_exterior_kernel_v2 "$input" "$output" > "$log" 2>&1
  rc=$?
  if [[ $rc -ne 0 ]]; then
    echo "FAIL $label rc=$rc $(date -Is)" | tee -a "$master"
    tail -40 "$log" >> "$master"
    echo "$rc" > "$status"
    exit "$rc"
  fi
  copies=$(find "$outdir" -maxdepth 1 -name "${label}.kernel.bin.copy*.i64le" | wc -l)
  echo "DONE $label copies=$copies $(date -Is)" | tee -a "$master"
done
echo 0 > "$status"
