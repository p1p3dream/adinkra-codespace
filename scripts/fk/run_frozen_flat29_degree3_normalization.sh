#!/usr/bin/env bash
# Use one authenticated degree-three solve to prepare rational reconstruction.
set -euo pipefail
cd "$(realpath "$1")"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2
bank=$(realpath "$2")
runner=$(cat literal.pid)
while kill -0 "$runner" 2>/dev/null; do
    s=$(ps -p "$runner" -o stat= || true)
    [[ -n $s && $s != Z* ]] || break
    sleep 3
done
test "$(jq -r .verified_full_layout mod257/field-result.json)" = true
test "$(jq -r .fit_rank mod257/field-result.json)" = 896
exec 9>normalized257.lock
flock -n 9
root=$PWD/normalized257
mkdir -p "$root"/{p257/negative,gaussian-inputs,factors}
ln -sfn "$PWD/signed" "$root/gaussian-inputs/signed"
ln -sfn "$PWD/anchor" "$root/gaussian-inputs/earlier"
for n in H24 scale25; do
    for ext in bin json; do
        ln -sfn "$PWD/mod257/$n.basis.$ext" "$root/p257/$n.basis.$ext"
    done
done
export PATH=/usr/local/cuda/bin:$PATH
fp=$root/p257/fixed
fm=$root/p257/negative
if [[ ${3:-} != --reuse-normalization ]]; then
python3 -u kit/stage_frozen_flat_literal_pivots_cuda.py mod257/fit mod257/dense-rank
cp mod257/fit/common-pivots*.json "$root/"
python3 -u kit/run_frozen_flat_top_bands.py stage fixtures anchor "$bank/stage.npz" "$fp" \
    --test-source mod257/merged-source.npz --field-source 257 --minimum-a 21 --minimum-metric 23 \
    --literal-pivots "$root/common-pivots.json"
mod257/compile-routes "$fp"
for key in A3-route-offsets.u64 A3-routes.bin A3-words.u32 B-imag.i32 band-stage.json metric-gauge.npz operands.npz source-keys.u32; do
    ln -sfn "$fp/$key" "$fm/$key"
done
for sign in 1 -1; do
    if [[ $sign == 1 ]]; then f=$fp; d=plus; else f=$fm; d=minus; fi
    python3 -u kit/run_frozen_flat_top_bands.py gpu "$bank" "$f" --prime 257 --imag-sign "$sign" \
        --gpu-metric-rows --raw-field-output
    python3 -u kit/fixed_frozen_flat30_gaussian_lift.py field "$f" "$root/common-pivots.json" "$fp/$d"
done
python3 -u kit/fixed_frozen_flat30_gaussian_lift.py pair "$fp/plus" "$fp/minus" "$fp/gaussian"
python3 -u kit/cache_frozen_flat30_literal_square.py build "$bank" "$fp" "$root/fixed-square-cache"
python3 -u kit/cache_frozen_flat30_literal_square.py control "$root/fixed-square-cache" "$fp"
else
    jq -e '.all_entries_match' "$root/fixed-square-cache/literal-square-control.json" >/dev/null
    jq -e --arg sha "$(sha256sum "$root/common-pivots.json" | cut -d' ' -f1)" \
        '.prime==257 and .common_pivots_sha256==$sha and (.fields|length)==2' \
        "$fp/gaussian/gaussian-residue.json" >/dev/null
    jq -e --arg sha "$(sha256sum "$fp/gaussian/gaussian-residue.npz" | cut -d' ' -f1)" \
        '.residue_sha256==$sha' "$fp/gaussian/gaussian-residue.json" >/dev/null
fi

g++ -O3 -march=native -DFK_RANK_PRIME=257 -std=c++17 kit/replay_frozen_sparse_rhs.cc -o "$root/replay"
for n in H24 scale25; do
    k=$root/factors/$n
    mkdir -p "$k"
    read -r m columns c d rank seed < <(jq -rs '[.[0].rows,.[0].columns,.[0].tail_columns,.[1].sketch_rows,.[1].rank_lower_bound,.[1].seed]|@tsv' \
        "mod257/$n.peel.json" "mod257/$n.sketch.json")
    python3 -u kit/reduce_frozen_flat_signed_coo.py "signed/$n.signed-coo" 257 "$k/original.coo"
    mod257/peel "$m" "$columns" "$k/original.coo" "$c" "$k/tail.coo" "$k/basis.plan" "$k/rhs.trace" > "$k/peel.json"
    t=$(jq -r .tail_rows "$k/peel.json")
    FK_SKETCH_FACTOR="$k/compact.factor" mod257/sketch "$t" "$c" "$k/tail.coo" "$d" "$seed" "$rank" > "$k/compact-factor-build.json"
    cp "$k/tail.coo" "$k/reference-tail.coo"
    cp "$k/basis.plan" "$k/reference-tail.plan"
    mkdir -p "$k/parity"
    python3 -u kit/verify_frozen_sparse_rhs_replay.py mod257/peel "$root/replay" "$k/original.coo" \
        "mod257/$n.basis.bin" "$k/reference-tail.coo" "$k/parity" "$c"
    python3 -u kit/verify_frozen_sparse_compact_rhs.py "$root/replay" "$k/original.coo" \
        "$k/parity" "$k/compact.factor" "$k/compact-factor-build.json"
done
python3 -u kit/lift_frozen_flat30_prime_power.py "$root" "$bank" "$root/factors" "$root/replay" \
    "$root/prime-power" --prime 257 --digits 24
