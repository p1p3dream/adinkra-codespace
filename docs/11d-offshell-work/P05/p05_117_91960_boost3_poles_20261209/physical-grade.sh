#!/bin/bash
set -euo pipefail
N=$1
S=$2
T=$3
j=$4
sha(){ shasum -a 256 "$1" | awk '{print $1}';}
test "$(sha "$N/sites.tsv")" = 1547cec29aba0d301051e6cef5654f1f48f3b0bfbb8b2c47590800e84d5dea2c
test "$(sha "$N/receipts/site-gate.json")" = 44140f97fdec3e2e34bad11e0d0e0d34d904bfb2a4088bc36a42c2a7d5be2c0d
test -s "$S/ordering.json"
for n in 1 3 5 7; do test -s "$S/j$n/transport-ready.sha256"; done
shasum -c "$S/j$j/transport-ready.sha256" > "$S/j$j/physical-preflight.log"
transport="$S/j$j/transport.tsv"
receipt="$S/native/j$j-native.json"
th=$(sha "$transport"); rh=$(sha "$receipt")
jq -e --arg j "$j" --arg th "$th" --arg rh "$rh" '.physical_reads==0 and (.results|length==1) and (.results[0] | (.degree==($j|tonumber)) and .full_inverse_pass and (.production_transport_sha==$th) and (.native_receipt_sha==$rh))' "$S/j$j/inverse.json" >/dev/null
mkdir "$S/j$j/physical.claim"
"$S/build/release/poles" "$T/tables.json" "$T/D_eta-single117-equation.json.gz" "$N/sites.tsv" "$transport" "$th" "$receipt" "$rh" > "$S/j$j/matrix.partial" 2> "$S/j$j/production.log"
mv "$S/j$j/matrix.partial" "$S/j$j/matrix.json"
shasum -a 256 "$S/j$j/matrix.json"
