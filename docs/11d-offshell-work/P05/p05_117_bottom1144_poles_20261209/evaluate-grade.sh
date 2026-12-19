#!/bin/sh
set -eu
# Private output directory per grade; a second launch fails before any physical read.
X=$(dirname "$0"); D=$1; N=$2; j=$3; T=$4; G=$5
J=$D/j$j
mkdir "$J"
pin(){ [ "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2" ]; }
case $j in
1) sha=2c20d15ebba99a723739ab03b821dbf4eac795a52fefd827e6d276350c143a4b ;;
3) sha=1e2c6221e0197516b554834d2daea1ec0c86a6827fd710d56dcea9aa22108339 ;;
5) sha=66dcf657378a10637ed651f48391082ec345f7f5ecbd6eddd752342f2f19c4dd ;;
7) sha=f313d6a363c43d0981ed1d4215190b55e0c64099d1931e10add6819f52faf25e ;;
*) exit 2 ;;
esac
pin "$G" 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
pin "$X/sites.tsv" eeea0ecea9c7fc890b35d4281bdb6428438be06dc39ebcb6b720c7b34779353e
pin "$N/j$j-native.tsv" "$sha"
"$D/geometry" "$G" "$N/j$j-native.tsv" "$J/transport.partial" >"$J/geometry.log" 2>&1
mv "$J/transport.partial" "$J/transport.tsv"
s=$(shasum -a 256 "$J/transport.tsv" | cut -d' ' -f1)
"$D/build/release/poles" "$T/tables.json" "$T/D_eta-single117-equation.json.gz" "$X/sites.tsv" "$J/transport.tsv" "$s" >"$J/matrix.partial" 2>"$J/production.log"
mv "$J/matrix.partial" "$J/matrix.json"
