#!/usr/bin/env bash
# Probe immutable prefixes of the running degree-three reconstruction.
set -euo pipefail
base=$(cd "$1" && pwd)
bank=$2
reducer=$3
shift 3
host=brandon@stonkbot
dst=$(cat "$base/degree3-remote-dir")
archive=$base/degree3-normalized257
localpy=.venv/bin/python
root=normalized257
power=${FK_LIVE_POWER_DIR:-prime-power-extended}
pid=${FK_LIVE_POWER_PID:-extend-lift257.pid}
[[ "$dst" =~ ^/mnt/data/[A-Za-z0-9._-]+$ && "$bank" =~ ^/mnt/data/[A-Za-z0-9._-]+$ ]]
[[ "$power" =~ ^[A-Za-z0-9._-]+$ && "$pid" =~ ^[A-Za-z0-9._-]+\.pid$ ]]
[[ -x "$reducer" && -x "$localpy" ]]

for k in "$@"; do
    [[ $k =~ ^[1-9][0-9]*$ ]]
    while :; do
        state=$(ssh -o BatchMode=yes "$host" "cd '$dst'; if test -f '$root/$power/prime-power-status.json'; then jq -r .digits_verified '$root/$power/prime-power-status.json'; else echo 0; fi")
        if (( state >= k )); then break; fi
        ssh -o BatchMode=yes "$host" "cd '$dst'; ps -p \$(cat '$pid') -o stat= | grep -qv '^[[:space:]]*Z'"
        sleep 8
    done
    save=$root/probe-digits-$k
    coeff=coefficients257-$k.json
    probe=rational-probe-${k}digits.json
    ssh -o BatchMode=yes "$host" "cd '$dst'; set -e; python3 -u kit/snapshot_frozen_flat_prime_power.py '$root/$power' '$save' '$k'; python3 -u kit/export_frozen_flat30_prime_power_coefficients.py '$root' '$save' '$root/$coeff'"
    rsync -az "$host:$dst/$root/$coeff" "$archive/"
    "$localpy" scripts/fk/probe_frozen_flat30_high_precision_coefficients.py \
        "$archive/$coeff" "$reducer" "$archive/$probe" --dimensions 5 9 14 21 31 --trials 3 \
        --holdout "$archive/holdout269" "$archive/holdout16381"
    jq -c '{prime_product_bits,all_shared_denominator_successes,nontrivial_candidate_fraction_count}' "$archive/$probe"
    if ! jq -e '.all_shared_denominator_successes>0' "$archive/$probe" >/dev/null; then continue; fi
    rsync -az "$archive/$probe" "$host:$dst/$root/"
    hit=$root/rational-recovery-${k}digits
    ssh -o BatchMode=yes "$host" "cd '$dst'; OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3 python3 -u kit/recover_frozen_flat30_weighted_candidate.py '$root' '$save' '$root/$probe' '$hit.json' --holdout holdout269/paired holdout-wide/16381"
    rsync -az "$host:$dst/$hit.json" "$archive/"
    if ! jq -e '.complete_candidate' "$archive/$(basename "$hit").json" >/dev/null; then continue; fi
    ssh -o BatchMode=yes "$host" "cd '$dst'; nohup bash kit/verify_frozen_flat29_degree3_rational_candidate.sh '$dst' '$bank' '$dst/$hit.candidate.json.gz' '$dst/$root/direct-check-$k' >'direct-check-$k.log' 2>&1 </dev/null & p=\$!; echo \$p >'direct-check-$k.pid'; ps -p \$p -o pid,stat,etime,comm"
    printf 'candidate at %s digits submitted to the independent direct check\n' "$k"
    break
done
