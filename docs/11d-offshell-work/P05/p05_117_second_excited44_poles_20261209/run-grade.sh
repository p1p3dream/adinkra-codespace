#!/bin/bash
set -euo pipefail
b=docs/11d-offshell-work/P05
p=$b/p05_117_second_excited44_poles_20261209
s=$1
hh=$2
k=$3
t=$4
dev=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
anchor="$b/p05_117_spinor1408_vacuum_transport_20261209/transport.log"
creator="$b/p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json"
sha(){ shasum -a 256 "$1" | awk '{print $1}'; }
pin(){ test "$(sha "$1")" = "$2"; }
pin "$p/sites.tsv" eeea0ecea9c7fc890b35d4281bdb6428438be06dc39ebcb6b720c7b34779353e
pin "$p/partial-sites.tsv" 4067efea5efc3efd037389c01ffa4ec429e0c55566a4b64c0e6bf24781ac64ae
pin "$dev" 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
test -s "$hh/j$k-index.jsonl"
mkdir "$s/j$k"
"$s/build/release/marked" --native "$b/p05_117_second_excited44_source_preflight_20261209/marked.json" "$creator" "$b/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json" "$dev" "$hh" "$s/native" "$k" > "$s/j$k/native.log" 2>&1
"$s/geometry" "$dev" "$s/native/j$k-native.tsv" "$s/j$k/transport.partial" > "$s/j$k/geometry.log" 2>&1
mv "$s/j$k/transport.partial" "$s/j$k/transport.tsv"
gsha=$(sha "$s/native/j$k-native.tsv")
tsha=$(sha "$s/j$k/transport.tsv")
"$s/build/release/inverse_transport" "$dev" "$anchor" "$s/native" "$s" "$k" "$gsha" "$tsha" > "$s/j$k/inverse.partial"
mv "$s/j$k/inverse.partial" "$s/j$k/inverse.json"
shasum -a 256 "$hh/j$k-index.jsonl" "$s/native/j$k-native.tsv" "$s/j$k/"{transport.tsv,inverse.json} > "$s/j$k/transport-ready.partial"
mv "$s/j$k/transport-ready.partial" "$s/j$k/transport-ready.sha256"
for panel in full partial; do
  mkdir "$s/j$k/$panel"
  roster="$p/sites.tsv"
  if test "$panel" = partial; then roster="$p/partial-sites.tsv"; fi
  "$s/build/release/poles" "$t/tables.json" "$t/D_eta-single117-equation.json.gz" "$roster" "$s/j$k/transport.tsv" "$tsha" > "$s/j$k/$panel/matrix.partial" 2> "$s/j$k/$panel/production.log"
  mv "$s/j$k/$panel/matrix.partial" "$s/j$k/$panel/matrix.json"
done
