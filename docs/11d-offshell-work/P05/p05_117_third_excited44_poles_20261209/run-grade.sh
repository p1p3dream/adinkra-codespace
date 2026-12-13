#!/bin/bash
set -euo pipefail
b=docs/11d-offshell-work/P05
p=$b/p05_117_third_excited44_poles_20261209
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
pin "$hh/assembly.json" ddd8c316066243048fd41246512ae88df5f9efadd7ede2e3bc68ea9670f2f552
pin "$hh/ordinals.tsv" 45a25bc3fd7ab2a41b6e557a8013f9b49aa65fb34f5cef73993eeacd2e063457
case $k in
1) h=0af5439ba12d57e42419d724fc55ec6d1d12b57d88aa42e8459d644742932789;;
3) h=987859730ee14a2094436c5433f8878f94de8c9cfbd18dc8c8a50e355c9c3e21;;
5) h=ae7901cac29144fc8ab59bcd4342cd933193bf5b366f0a465c490a610558df37;;
7) h=714de4a83062e3228508bb95dc91706573b71d0f61e02fd865c9a98dd4e4b04c;;
*) exit 2;;
esac
pin "$hh/j$k-index.jsonl" "$h"
mkdir "$s/j$k"
"$s/build/release/marked" --native "$b/p05_117_third_excited44_marked_frame_20261209/marked.json" "$creator" "$b/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json" "$dev" "$hh" "$s/native" "$k" > "$s/j$k/native.log" 2>&1
"$s/geometry" "$dev" "$s/native/j$k-native.tsv" "$s/j$k/transport.partial" > "$s/j$k/geometry.log" 2>&1
mv "$s/j$k/transport.partial" "$s/j$k/transport.tsv"
gsha=$(sha "$s/native/j$k-native.tsv")
tsha=$(sha "$s/j$k/transport.tsv")
"$s/build/release/inverse_transport" "$dev" "$anchor" "$s/native" "$s" "$k" "$gsha" "$tsha" > "$s/j$k/inverse.partial"
mv "$s/j$k/inverse.partial" "$s/j$k/inverse.json"
shasum -a 256 "$hh/j$k-index.jsonl" "$s/native/j$k-native.tsv" "$s/j$k/"{transport.tsv,inverse.json} > "$s/j$k/transport-ready.partial"
mv "$s/j$k/transport-ready.partial" "$s/j$k/transport-ready.sha256"
