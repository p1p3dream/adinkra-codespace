#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3
b=normalized257
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
g28=$(cat group28-progress-log)
p=$(cat prime-power-next.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
jq -e '.digits_verified==896' "$b/prime-power-896/prime-power-status.json" >/dev/null
jq -e '.full_literal_residuals_zero' "$b/independent-448/checked-quartic-full.json" >/dev/null
jq -e '.byte_identical_digits' "$b/wavefront-digit-parity.json" >/dev/null
for _ in $(seq 1 120); do
    test ! -f "$b/rational-probe-896.json" || break
    sleep 5
done
jq -e '.prime_power_exponent==896 and .prime_product_bits==7174 and .all_shared_denominator_successes==0'   "$b/rational-probe-896.json" >/dev/null
until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 9800 ]]; do sleep 8; done
cursor=$(tail -1 "$g28" | jq -r '.group_progress.words_completed // 752')
test "$cursor" -lt 690
out=$b/prime-power-1408
mkdir -p "$out"
python3 -u kit/lift_frozen_flat_degree4_prime_power.py anchor "$d3/signed" "$d3/mod257" signed mod257-wide \
    "$b/common-pivots.json" "$b/gaussian" "$b/exact-pivot-operator" "$b/root-factors" \
    literal-sample/geometry/source-keys.u32 "$out" --digits 1408 --resume-from "$b/prime-power-896" \
    --resident "$b/root-factors/wavefront-resident" --resident-names H23 H21 --wavefront &
p=$!
echo "$p" > continuation-1408-worker.pid
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do
    cursor=$(tail -1 "$g28" | jq -r '.group_progress.words_completed // 0' || true)
    if [[ $cursor =~ ^[0-9]+$ && $cursor -ge 710 ]]; then touch "$out/stop-after-digit"; break; fi
    sleep 10
done
wait "$p"
