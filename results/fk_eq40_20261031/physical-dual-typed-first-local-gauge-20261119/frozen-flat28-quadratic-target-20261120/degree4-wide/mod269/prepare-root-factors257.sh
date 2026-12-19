#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
d3=/mnt/data/fk-flat28-degree3.UynwaoTb
out=$PWD/normalized257/root-factors
mkdir -p "$out"
export PATH=/usr/local/cuda/bin:$PATH
g++ -O3 -march=native -DFK_RANK_PRIME=257 -std=c++17 kit/replay_frozen_sparse_rhs.cc -o "$out/replay"
for n in H21 scale22 H23 scale24; do
    root=$PWD/mod257-wide
    signed=$PWD/signed
    if [[ $n == H23 || $n == scale24 ]]; then root=$d3/mod257; signed=$d3/signed; fi
    f=$out/$n
    mkdir -p "$f"
    read -r m cols c sketch_rows rank seed < <(
      jq -rs '[.[0].rows,.[0].columns,.[0].tail_columns,.[1].sketch_rows,.[1].rank_lower_bound,.[1].seed]|@tsv'         "$root/$n.peel.json" "$root/$n.sketch.json")
    python3 -u kit/reduce_frozen_flat_signed_coo.py "$signed/$n.signed-coo" 257 "$f/original.coo"
    expected=$(jq -r .input_sha256 "$root/$n.basis.json")
    echo "$expected  $f/original.coo" | sha256sum -c -
    prlimit --as=$((14*2**30)) -- "$root/peel" "$m" "$cols" "$f/original.coo" "$c"       "$f/tail.coo" "$f/basis.plan" "$f/rhs.trace" > "$f/peel.json"
    jq -e --slurp '
      def shape: [.rows,.columns,.tail_columns,.tail_rows,.sparse_rank,.row_updates,.tail_nonzero,.prime];
      (.[0]|shape)==(.[1]|shape)' "$f/peel.json" "$root/$n.peel.json" >/dev/null
done
for tracker in normalization257.pid exact-pivot-operator.pid; do
    p=$(cat "$tracker")
    while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
done
for n in H21 scale22 H23 scale24; do
    root=$PWD/mod257-wide
    if [[ $n == H23 || $n == scale24 ]]; then root=$d3/mod257; fi
    f=$out/$n
    read -r t c d rank seed < <(jq -rs '[.[0].tail_rows,.[0].tail_columns,.[1].sketch_rows,.[1].rank_lower_bound,.[1].seed]|@tsv'         "$f/peel.json" "$root/$n.sketch.json")
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8500 ]]; do sleep 10; done
    FK_SKETCH_FACTOR="$f/compact.factor" "$root/sketch" "$t" "$c" "$f/tail.coo" "$d" "$seed" "$rank" > "$f/compact-factor-build.json"
    test "$(jq -r .rank_lower_bound "$f/compact-factor-build.json")" = "$rank"
    sha256sum "$f"/{original.coo,tail.coo,basis.plan,rhs.trace,compact.factor,compact-factor-build.json} > "$f/factors.sha256"
done
printf 'local root factor construction complete; nonhomogeneous replay not yet checked\n'
