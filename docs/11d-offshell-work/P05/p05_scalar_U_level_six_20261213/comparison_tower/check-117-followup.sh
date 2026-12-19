#!/bin/sh
# Receipt check only. No solver, job, extraction to disk, or remote calls.
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c followup117.sha256
for m in opposite ray19 null-order gd-wave volume19; do
  shasum -a 256 -c "$m.sha256"
done
(
  cd ../../p05_117_kinetic_test_20261209
  shasum -a 256 -c PACKAGE.sha256
  cd dual
  shasum -a 256 -c ORDERED-SWAP-SHA256SUMS
)
for m in ambient ward_residue; do
  (cd "../../p05_117_transverse_restriction_20261212/regular/$m" && shasum -a 256 -c decision.sha256)
done
if [ "$#" -eq 1 ]; then
  manifest=$PWD/gd-banks.sha256
  (cd "$1" && shasum -a 256 -c "$manifest")
elif [ "$#" -ne 0 ]; then
  exit 2
else
  echo "Optional scratch banks not checked; supply absolute gdjet path."
fi
echo "Receipt hashes only, not a replay of the proofs."
