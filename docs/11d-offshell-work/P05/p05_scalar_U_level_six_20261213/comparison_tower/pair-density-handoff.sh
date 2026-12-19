#!/bin/sh
# Consume only the completed local receipts. No process polling or retries.
set -eu
cd "$(dirname "$0")"
for f in pairprice-output.sha256 paircharge-output.sha256 pairscreen-v2-output.sha256
do
  test -s "$f" || { echo "Incomplete stage: $f. Inspect first." >&2; exit 1; }
done
for f in pairprice-input.sha256 pairprice-output.sha256 \
         paircharge-input.sha256 paircharge-output.sha256 \
         pairscreen-input.sha256 pairscreen-v2-input.sha256 pairscreen-v2-output.sha256
do
  shasum -a 256 -c "$f" >/dev/null
done
echo 'Verified completed stages: price, unscaled charge, screen v2.'
if test -e pair-density.sha256; then
  shasum -a 256 -c pair-density.sha256 >/dev/null
  echo 'Receipt already sealed. Verification only.'
  exit 0
fi
set -C
shasum -a 256 pair-density-handoff.sh PAIR-DENSITY-REVIEW.md pair-density-hand.txt \
    PAIR-PRICE.md PAIR-CHARGED.md PAIR-SCREEN.md pairprice-started.txt \
    pairprice-output.sha256 paircharge-output.sha256 pairscreen-v2-output.sha256 \
    ten_pairprice.log ten_paircharge.log ten_pairscreen.log >pair-density.sha256
shasum -a 256 -c pair-density.sha256
