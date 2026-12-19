#!/bin/sh
# Receipt verification only. Does not run the physical stencils.
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c INPUTS.sha256 >/dev/null
shasum -a 256 -c PACKAGE.sha256 >/dev/null
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
tar -xzf evidence/node-banks.tar.gz -C "$w"
cargo build --offline --release --locked --manifest-path source/scalar/Cargo.toml --bin rule --bin audit --bin diagonal --target-dir "$w/build" >/dev/null
b="$w/build/release"
for d in 6 8; do
 grid=evidence/grid.tsv; nodes=scalar-nodes
 if [ "$d" = 6 ]; then grid=evidence/stf-grid.tsv; nodes=stf-nodes; fi
 "$b/rule" "$d" "$grid" "evidence/old$d" "$w/rule$d"
 cmp "$w/rule$d" "evidence/reduced$d.tsv"
 "$b/audit" "$d" "$grid" "evidence/old$d" "evidence/reduced$d.tsv" "$w/$nodes" >"$w/result$d"
 cmp "$w/result$d" "evidence/check$d.log"
done
"$b/diagonal" "$w/result8" evidence/reduced-post-drain.json ../p05_117_cubic_ward_correction_20261209/k64.tsv source/grade8/cayley.log > "$w/decision.json"
cmp "$w/decision.json" decision.json

mkdir "$w/pilot-rows"
mv "$w/scalar-nodes/pilot.jsonl" "$w/scalar-nodes/pilot4.jsonl" "$w/pilot-rows/"
cargo build --offline --release --locked --manifest-path audit/interpolation/Cargo.toml --target-dir "$w/interp-build" >/dev/null
"$w/interp-build/release/p05-second-scalar-exact" evidence/grid.tsv "$w/scalar-nodes" "$w/independent.json" "$w/pilot-rows/pilot.jsonl" "$w/pilot-rows/pilot4.jsonl"
jq -e --slurpfile expected audit/interpolation/final.json '.identified==true and .parts==$expected[0].parts and .total==$expected[0].total' "$w/independent.json" >/dev/null
printf '%s\n' 'PASS: exact 4 signed entries, contrast, forward difference and masked controls; no physical replay.'
