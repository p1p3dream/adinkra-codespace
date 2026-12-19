#!/bin/sh
set -eu
cd "$(dirname "$0")"
while [ ! -s actual/SHA256SUMS ];do sleep 60;done
jq -en 'input as $a|input as $b|($a.a==$b.a and $a.b6==$b.b6 and $a.tables==$b.tables and $a.quadratic_gram_only_inverse_E==$b.quadratic_gram_only_inverse_E)' actual/decision.json spectral/decision.json >/dev/null
printf '%s\n' 'Generic and spectral joins agree: scalar series, b6, even and signed upper table hashes, full inverse series.' >actual/.cross.$$; ln actual/.cross.$$ actual/spectral-crosscheck.txt
