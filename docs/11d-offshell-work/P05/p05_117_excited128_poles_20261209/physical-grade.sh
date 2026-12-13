#!/bin/sh
set -eu
# Once-only grade lock and atomic matrix receipt.
D=$1; TABLES=$2; SEED=$3; TRANSPORT=$4; SHA=$5; GRADE=$6
case ${7:-top} in
top) SITE=top.tsv; PIN=69ef0825ec31b7e4e9d9848a20732d3dc4b6c7353d24935520dd816e292f54e0; J="$D/j$GRADE" ;;
reserve) SITE=reserve.tsv; PIN=b29a618d2519aeef7bf713a5c6d4f4db0bc3b7669bfec9494436601acffd879d; J="$D/reserve/j$GRADE" ;;
*) exit 2 ;;
esac
case $GRADE in 0|2|4|6|8) ;; *) exit 2 ;; esac
pin(){ test "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2"; }
pin "$TABLES" 7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1
pin "$TRANSPORT" "$SHA"
pin "$D/$SITE" "$PIN"
mkdir "$J"
printf '%s\n' "$SHA" > "$J/transport.sha"
"$D/build/release/poles" "$TABLES" "$SEED" "$D/$SITE" "$TRANSPORT" "$SHA" "$GRADE" > "$J/matrix.partial" 2> "$J/production.log"
mv "$J/matrix.partial" "$J/matrix.json"
shasum -a 256 "$J/matrix.json"
