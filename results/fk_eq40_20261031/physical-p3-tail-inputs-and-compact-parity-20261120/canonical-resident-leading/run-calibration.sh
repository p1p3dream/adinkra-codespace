#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3 LC_ALL=C
q=/mnt/data/fk-resume-20261119.d84iRB
tailref=/mnt/data/fk-p3-compact-tail-canaries.ejedWtgp
g=/mnt/data/fk-flat28-degree4.SBNwUE3o
maps=/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824
bank=$(readlink -f /proc/39315/cwd)
p=$(cat build-private.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 5; done
sha256sum -c built.sha256
cp "$tailref/late-bank.sha256" .
(cd "$bank"; sha256sum -c "$OLDPWD/late-bank.sha256")
while read -r h f; do mkdir -p "${f%/*}"; if ! test -e "$f"; then cp -- "$bank/$f" "$f"; fi; done < late-bank.sha256
sha256sum -c late-bank.sha256
for t in prime-power-extra holdout277; do
    p=$(cat "$g/$t.pid")
    while s=$(ps -p "$p" -o stat=) && [[ -n "$s" && "$s" != Z* ]]; do sleep 10; done
done
cmd=(target/release/adinkra-codespace adynkra-11d-second-momentum-p3-gpu-leading-stream)
control() {
    local group="$1" range="$2" mode="$3" out="$4"
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8200 ]]; do sleep 12; done
    ADYNKRA_GPU_CACHE_PREPARED_PBW=1 ADYNKRA_GPU_SPARSE_LEADING_HOOK=2 \
    ADYNKRA_GPU_RESIDENT_LEADING_HOOK="$mode" ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING="$mode" \
        "${cmd[@]}" "$group" "$maps" "$out" "$range" 0 5368709120 > "$out.log" 2>&1
}
control 0 all 0 baseline0
control 0 all 1 resident0
control 32 0:2 1 resident32
control 32 0:2 0 baseline32
part="$tailref/group-32/0/jobs/p3-g32-mp012/checkpoint.json"
python3 -u verify_canonical_leading_stream.py "$PWD" "$part" "$q/publication-overlay" \
    baseline0/leading-g00-w00000-00006.json resident0/leading-g00-w00000-00006.json \
    baseline32/leading-g32-w00000-00002.json resident32/leading-g32-w00000-00002.json calibration.json \
    --partial-sha 7a009dd2b7c2a217dcde12ce9c672e7bc42d5528758b42a2c0f085770b7f95ad
