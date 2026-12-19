#!/usr/bin/env bash
set -uo pipefail
cd "$(dirname "$0")/../../.."
jobs=results/q2_stage/pa_globality_pd16_projectors_v1/jobs_full_v1.tsv
binary=results/q2_stage/pa_globality_pd16_projectors_v1/pa_globality_projector
master=results/q2_stage/pa_globality_pd16_projectors_v1/full_batch_v1.log
status=results/q2_stage/pa_globality_pd16_projectors_v1/full_batch_v1.status
: > "$master"
tail -n +2 "$jobs" | while IFS=$'\t' read -r ordinal record source target copies copy nullity fixture width output; do
  log="${output%.bin}.log"
  if [[ -s "$output" ]]; then
    printf 'SKIP %s %s %s %s rows=%s %s\n' "$ordinal" "$source" "$target" "$copy" "$nullity" "$(date -Is)" | tee -a "$master"
    continue
  fi
  printf 'BEGIN %s %s %s %s rows=%s %s\n' "$ordinal" "$source" "$target" "$copy" "$nullity" "$(date -Is)" | tee -a "$master"
  "$binary" "$source" "$target" "$copies" "$copy" "$nullity" "$fixture" "$width" "$output" > "$log" 2>&1
  rc=$?
  if [[ $rc -ne 0 ]]; then
    printf 'FAIL %s %s %s %s rc=%s %s\n' "$ordinal" "$source" "$target" "$copy" "$rc" "$(date -Is)" | tee -a "$master"
    tail -60 "$log" >> "$master"
    echo "$rc" > "$status"
    exit "$rc"
  fi
  bytes=$(stat -c %s "$output")
  printf 'DONE %s %s %s %s rows=%s bytes=%s %s\n' "$ordinal" "$source" "$target" "$copy" "$nullity" "$bytes" "$(date -Is)" | tee -a "$master"
done
rc=${PIPESTATUS[1]}
echo "$rc" > "$status"
exit "$rc"
