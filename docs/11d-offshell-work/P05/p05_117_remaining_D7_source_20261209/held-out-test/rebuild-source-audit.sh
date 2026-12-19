#!/bin/sh
# Reconstruct the determinant functional only after the independent h(t) admission.
set -eu
e=$1
x=$2
bin=$3
h=$(jq -er 'select(.schema=="p05-held-residual-terminal-independent-v1" and .prime==65521 and .ell_order== -2 and .extra_scale==1 and .keys==3828 and .signed==((.normalized_ell + .constant)%65521))|.signed' "$e/ht/admitted.json")
"$bin" "$e" "$x" "$x" "$x/sealed/lower-stencil.json" "$x/fold/raw-h-t.json" "$h"
