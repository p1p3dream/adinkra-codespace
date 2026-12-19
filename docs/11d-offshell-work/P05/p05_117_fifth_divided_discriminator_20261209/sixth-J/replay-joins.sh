#!/bin/sh
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d)
trap 'rm -r "$T"' EXIT
export CARGO_TARGET_DIR="$T/target"
cargo build --quiet --release --offline --bin banks --bin rule --bin n1 --bin join --bin check --bin square
: > "$T/old.ids"
"$T/target/release/rule" 6 grid.tsv "$T/old.ids" "$T/weights.tsv"
cmp weights.tsv "$T/weights.tsv"
"$T/target/release/banks" ../fifth-h2/Jhat.checked.tsv grid.tsv weights.tsv "$T/Jhat.tsv"
cmp Jhat.tsv "$T/Jhat.tsv"
"$T/target/release/n1" ../fifth-h2/weights.tsv ../fifth-h2/physics.jsonl ../fifth-h2/shard1.jsonl > "$T/n1.json"
cmp n1.json "$T/n1.json"
"$T/target/release/join" > "$T/joined.json"
cmp joined.json "$T/joined.json"
"$T/target/release/check"
"$T/target/release/square" ../fifth-h2/Jhat.checked.tsv correction.tsv.K64.tsv
