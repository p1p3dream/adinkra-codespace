#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c receipt-index.sha256
for d in . old_minimal spinor mixed first_slice gauge_rigidity minimal_tower; do
  (cd "$d"; for f in *.sha256; do
    if [ "$f" != receipt-index.sha256 ]; then shasum -a 256 -c "$f"; fi
  done)
done
