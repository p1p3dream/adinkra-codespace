#!/bin/sh
set -eu
# Reads only sealed inputs. Match the producer file by the auditor's full hash,
# not by a mutable name or by its position among intermediate joins.
bin=$1
P=docs/11d-offshell-work/P05
D=$P/p05_117_157696_admission_20261209
I=$P/p05_117_157696_independent_audit_20261209/joined-admitted.json
M=$P/p05_117_third_excited128_poles_20261209/receipts
test -s "$I"
want=$(jq -er '.producer_join_check.producer_join_sha' "$I")
case "$want" in *[!0-9a-f]*) exit 2;; esac
test "${#want}" -eq 64
for f in "$M"/*joined*.json; do
  test -s "$f" || continue
  got=$(shasum -a 256 "$f" | cut -c1-64)
  if test "$got" = "$want"; then
    "$bin" 157696 "$P" "$f" "$I" >"$D/.final.tmp"
    mv "$D/.final.tmp" "$D/final.json"
    exit 0
  fi
done
exit 3
