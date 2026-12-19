#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3 LC_ALL=C
q=/mnt/data/fk-resume-20261119.d84iRB
g28=/mnt/data/fk-p3-g28-native-full.4cr2AB8b
g29=$q/native-full-g29.uG6386En
g30=/mnt/data/fk-p3-g30-compact-full.lZOwMx5B
refs=/dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref
auditdir=$q/covariant-publication-join-v2
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
p=$(cat calibration.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 6; done
jq -e '.full_group_output_matches_both_paths and .later_bounded_output_matches_both_paths' calibration.json >/dev/null
sha256sum -c built.sha256
sha256sum -c late-bank.sha256
mkdir -p complete-rows
export ADYNKRA_GPU_RESIDENT_LEADING_HOOK=1 ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING=1
export ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2
succeeded() {
  local f="$1/probe-output/jobs/p3-g$2-mp012/status.json"
  [[ -f "$f" ]] && jq -e '.event=="terminal" and .state=="succeeded"' "$f" >/dev/null 2>&1
}
for n in $(seq 43 -1 30) 28 27; do
    if succeeded "$q" "$n"; then continue; fi
    if [[ $n == 28 ]] && succeeded "$g28" "$n"; then continue; fi
    if [[ $n == 30 ]] && succeeded "$g30" "$n"; then continue; fi
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8200 ]]; do sleep 10; done
    printf '%s start canonical leading group %s\n' "$(date -u +%FT%TZ)" "$n"
    target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream "$n" "$maps" \
        complete-rows all 0 5368709120 > "leading-$n.log" 2>&1
    printf '%s published canonical leading group %s\n' "$(date -u +%FT%TZ)" "$n"
done
if ! test -s "$auditdir/rank-published.sha256"; then exit 2; fi
(cd "$auditdir"; sha256sum -c rank-published.sha256)
python3 -u seal_canonical_leading_full_rank.py "$q/publication-overlay" "$q" "$refs" \
  "$auditdir/covariant-prefix-0-26-plus-native-29.json" calibration.json complete-rows \
  "$auditdir/rank-published" canonical-leading-full-rank.json \
  --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
  --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
  --isolated "28:$g28" --isolated "29:$g29" --isolated "30:$g30"
