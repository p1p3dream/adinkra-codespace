#!/bin/sh
set -eu
P=docs/11d-offshell-work/P05
D=$P/p05_117_28798_58344_admission_20261209
I=$P/p05_117_28798_58344_independent_audit_20261209
BIN=$1; s=$2
case "$s" in
28798) M=$P/p05_117_second_excited44_poles_20261209/receipts/joined114.json;;
58344) M=$P/p05_117_third_excited84_poles_20261209/receipts/joined-160.json;;
*) exit 2;; esac
"$BIN" "$s" "$P" "$M" "$I/joined-$s.json" >"$D/$s/.final.tmp"
mv "$D/$s/.final.tmp" "$D/$s/final.json"
