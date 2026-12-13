#!/bin/bash
set -euo pipefail
D=docs/11d-offshell-work/P05
N=$D/p05_117_third_excited128_transport_20261209
S=$1
H=$2
j=$3
case $j in 0|2|4|6|8) ;; *) exit 2;; esac
dev=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
creator="$D/p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json"
frame="$D/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json"
anchor="$D/p05_117_spinor1408_vacuum_transport_20261209/transport.log"
mark="$D/p05_117_third_excited128_marked_preflight_20261209/mark.json"
atlas="$N/parents/marked-vstar.json"
sha(){ shasum -a 256 "$1"|awk '{print $1}'; }
pin(){ test "$(sha "$1")" = "$2"; }
pin "$atlas" 703571d87e75725dc1db06501e48cc38e5ebcb9a48f8044e1e1cce6cee58f84a
pin "$mark" d0d46fdd9c9e05230226e3c25876dc5dcd26f24504475faa09d6b8b679cf1967
pin "$H/assembly.json" dadf31a0d561ad623dae5f2bf5b8abeabcdd1078557ce4d0f8255c359670a8c0
pin "$H/ordinals.tsv" d6bba3d6b2ddd00d0e1381b98e42db6b8a50a06bd5ffbfea5e891825b79bc3cb
case $j in
0) ih=204d8ec27e6a36ec5f4f317a4030d021c20aab68304c82e25845d2d557ddd775;;
2) ih=d45a9de8a9f72079c6dd15acdf192979aaa31df8e9d4acb54897231ed8d46a37;;
4) ih=531833d2f9b4a0761e6482dffab991306352694ffa3db623c33ddfe9d99c0b2d;;
6) ih=b6f0f0378a2cb24e4f4678456a2a910ebf77d88c6e3abb5c9d00491fd5217c57;;
8) ih=686cd470872f59a47fb7e951538f1734f85e8df2b84eb543aafb8b408dd68dc5;;
esac
pin "$H/j$j-index.jsonl" "$ih"
mkdir "$S/j$j"
"$S/build/release/marked" --native "$atlas" "$creator" "$frame" "$dev" "$H" "$S/native" "$j" > "$S/j$j/native.log" 2>&1
"$S/geometry" "$dev" "$S/native/j$j-native.tsv" "$S/j$j/transport.partial" > "$S/j$j/geometry.log" 2>&1
mv "$S/j$j/transport.partial" "$S/j$j/transport.tsv"
gh=$(sha "$S/native/j$j-native.tsv")
th=$(sha "$S/j$j/transport.tsv")
"$S/build/release/inverse_transport" "$dev" "$anchor" "$S/native" "$S" "$j" "$gh" "$th" > "$S/j$j/inverse.partial"
mv "$S/j$j/inverse.partial" "$S/j$j/inverse.json"
shasum -a 256 "$H/j$j-index.jsonl" "$atlas" "$mark" "$S/native/j$j-native.tsv" "$S/native/j$j-native.json" "$S/j$j/"{transport.tsv,inverse.json} > "$S/j$j/ready.partial"
mv "$S/j$j/ready.partial" "$S/j$j/transport-ready.sha256"
