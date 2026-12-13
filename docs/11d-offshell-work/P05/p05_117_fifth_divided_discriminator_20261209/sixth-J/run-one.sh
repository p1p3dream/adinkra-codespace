#!/bin/sh
set -eu
D=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
I=$1
case "$I" in ''|*[!0-9]*) exit 2;; esac
cd "$D"
mkdir -p nodes claims
test ! -e "nodes/$I.json"
mkdir "claims/$I"
R=/Users/brandon/code/adinkra-codespace
/usr/bin/time -l ./target/release/p05-second-scalar-exact "$R/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin" /private/tmp/p05-117-highest.dICxVc/D_eta-single117-equation.json.gz "$R/docs/11d-offshell-work/P05/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json" Jhat.tsv "$I" > "claims/$I/receipt.tmp" 2> "claims/$I/run.log"
test "$(wc -l < "claims/$I/receipt.tmp" | tr -d ' ')" = 1
ln "claims/$I/receipt.tmp" "nodes/$I.json"
