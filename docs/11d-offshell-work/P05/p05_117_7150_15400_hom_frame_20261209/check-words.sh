#!/bin/sh
set -eu
# Caller supplies authenticated atlas and its independently recorded hash, and the physical producer's native input folder. No physical row is read.
P=docs/11d-offshell-work/P05
D=$P/p05_117_7150_15400_hom_frame_20261209
X=$1; S=$2; A=$3; SHA=$4; N=$5
for j in 1 3 5 7; do
 until test -s "$N/j$j-native.json"; do sleep 2; done
 "$X/build/release/wordcheck" word "$A" "$P/p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json" "$P/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json" "$X/$S" "$N" "$j" "$S" "$SHA" > "$X/$S/words$j.tmp"
 cp "$X/$S/words$j.tmp" "$D/$S/words$j.json"
done
