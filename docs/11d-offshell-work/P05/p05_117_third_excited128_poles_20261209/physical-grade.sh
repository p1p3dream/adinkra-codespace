#!/bin/sh
set -eu
D=$1; TABLES=$2; SEED=$3; TRANSPORT=$4; TSHA=$5; GRADE=$6; INVERSE=$7; ISHA=$8
case $GRADE in 0|2|4|6|8) ;; *) exit 2 ;; esac
J="$D/j$GRADE"
pin(){ test "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2"; }
case ${P05_PANEL:-primary} in
primary) sites_pin=0d216bddd23750235da2aeb064a287765a5cc3af1edcc9d319f007c07b745d14;;
reserve) sites_pin=f20067541ead7fb8cb84eac7b4e47ff5f0cd4f16e3030121b2dcf694f91ba322;;
*) exit 2;;
esac
pin "$D/sites.tsv" "$sites_pin"
pin "$TABLES" 7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1
pin "$TRANSPORT" "$TSHA"; pin "$INVERSE" "$ISHA"
jq -e --arg j "$GRADE" --arg sha "$TSHA" '.physical_reads==0 and (.results|length==1) and (.results[0] | (.degree==($j|tonumber)) and .full_inverse_pass and (.production_transport_sha==$sha))' "$INVERSE" >/dev/null
mkdir "$J"
printf '%s\n' "$TSHA" > "$J/transport.sha"
printf '%s\n' "$ISHA" > "$J/inverse.sha"
"$D/build/release/poles" "$TABLES" "$SEED" "$D/sites.tsv" "$TRANSPORT" "$TSHA" "$GRADE" >"$J/matrix.partial" 2>"$J/production.log"
mv "$J/matrix.partial" "$J/matrix.json"
shasum -a 256 "$J/matrix.json"
