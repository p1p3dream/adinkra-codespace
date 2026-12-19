#!/bin/bash
set -euo pipefail
N=$1
S=$2
T=$3
j=$4
panel=$5
sha(){ shasum -a 256 "$1" | awk '{print $1}';}
case $panel in
full) rows=sites.tsv; rs=eeea0ecea9c7fc890b35d4281bdb6428438be06dc39ebcb6b720c7b34779353e;;
partial) rows=partial-sites.tsv; rs=4067efea5efc3efd037389c01ffa4ec429e0c55566a4b64c0e6bf24781ac64ae;;
reserve) rows=reserve-sites.tsv; rs=298dfd0d6e3487e38b8e804454631ef6bf490dbc36ae575e95fee47deea29aee;;
extra) rows=extra-sites.tsv; rs=f79fcf249212018c361328fb98099a16787daa90627e009da5c81624b3925d45;;
*) exit 2;;
esac
test "$(sha "$N/$rows")" = "$rs"
test -s "$S/ordering.json"
for k in 1 3 5 7; do test -s "$S/j$k/transport-ready.sha256"; done
shasum -c "$S/j$j/transport-ready.sha256" > "$S/j$j/$panel-input-check.log"
transport="$S/j$j/transport.tsv"
th=$(sha "$transport")
jq -e --arg j "$j" --arg sha "$th" '.physical_reads==0 and (.results|length==1) and (.results[0] | (.degree==($j|tonumber)) and .full_inverse_pass and (.production_transport_sha==$sha))' "$S/j$j/inverse.json" >/dev/null
mkdir "$S/j$j/$panel"
"$S/build/release/poles" "$T/tables.json" "$T/D_eta-single117-equation.json.gz" "$N/$rows" "$transport" "$th" > "$S/j$j/$panel/matrix.partial" 2> "$S/j$j/$panel/production.log"
mv "$S/j$j/$panel/matrix.partial" "$S/j$j/$panel/matrix.json"
shasum -a 256 "$S/j$j/$panel/matrix.json"
