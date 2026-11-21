#!/usr/bin/env bash
# Audit immutable prefixes of the wide PBW28 lift, then submit a real candidate.
set -euo pipefail
base=$(cd "$1" && pwd)
reducer=$(realpath "$2")
shift 2
host=brandon@stonkbot
dst=$(cat "$base/degree4-remote-dir")
[[ "$dst" =~ ^/mnt/data/[A-Za-z0-9._-]+$ && -x "$reducer" ]]
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
remote=normalized257
archive=$base/degree4-wide/normalization257
mkdir -p "$archive"/{probes,holdout269}
for f in gaussian-residue.json gaussian-residue.npz; do
    scp -q -o BatchMode=yes "$host:$dst/$remote/holdout269/$f" "$archive/holdout269/"
done
for k in "$@"; do
    [[ "$k" =~ ^[1-9][0-9]*$ ]]
    power=prime-power-448; pid=prime-power-continued.pid
    if (( k > 448 )); then power=prime-power-896; pid=prime-power-next.pid; fi
    if (( k > 896 )); then power=prime-power-1408; pid=prime-power-extra.pid; fi
    while :; do
        seen=$(ssh -o BatchMode=yes "$host" "cd '$dst'; f='$remote/$power/prime-power-status.json'; if test -f \$f; then jq -r .digits_verified \$f; else echo 0; fi")
        if (( seen >= k )); then break; fi
        ssh -o BatchMode=yes "$host" "cd '$dst'; ps -p \$(cat '$pid') -o stat= | grep -Evq '^Z'"
        sleep 8
    done
    coeff=coefficients-$k.json
    status=coefficients-$k-status.json
    rec=rational-probe-$k.json
    ssh -o BatchMode=yes "$host" "cd '$dst' && python3 -u kit/export_frozen_flat_degree4_coefficients.py anchor '$d3/mod257' mod257-wide '$remote/common-pivots.json' '$remote/$power' '$remote/$coeff' --last $k"
    for f in "$coeff" "$status"; do scp -q -o BatchMode=yes "$host:$dst/$remote/$f" "$archive/probes/"; done
    .venv/bin/python scripts/fk/probe_frozen_flat30_high_precision_coefficients.py \
        "$archive/probes/$coeff" "$reducer" "$archive/probes/$rec" \
        --holdout "$archive/holdout269" --dimensions 5 9 14 21 --trials 3
    .venv/bin/python scripts/fk/audit_frozen_flat_prime_power_height.py \
        "$archive/probes/$coeff" "$archive/probes/$status" "$archive/probes/rational-height-$k.json"
    jq -c '{prime_power_exponent,prime_product_bits,nontrivial_candidate_fraction_count,all_shared_denominator_successes}' \
       "$archive/probes/$rec"
    if ! jq -e '.all_shared_denominator_successes>0' "$archive/probes/$rec" >/dev/null; then continue; fi
    den=proposed-denominator-$k.txt
    jq -r '.first_coefficient_consistent_denominators[0]' "$archive/probes/$rec" > "$archive/probes/$den"
    scp -q -o BatchMode=yes "$archive/probes/$den" "$host:$dst/$remote/$den"
    out="$remote/rational-candidate-$k"
    ssh -o BatchMode=yes "$host" "cd '$dst'; nohup env OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 -u kit/verify_frozen_flat_degree4_factored.py kit anchor '$d3/signed' '$d3/mod257' signed mod257-wide '$remote/common-pivots.json' '$remote/$power' '$prior' '$remote/complete-template' '$remote/full-exact-operator' '$out' --last $k --denominator '$remote/$den' --holdout '$remote/holdout269' < /dev/null >'candidate-$k.log' 2>&1 & echo \$! > 'candidate-$k.pid'"
done
