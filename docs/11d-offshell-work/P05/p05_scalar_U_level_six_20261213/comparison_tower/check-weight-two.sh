#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh check-reduction.sh
for file in weight-two h-low t-low c1-pure c1-singles ab-low cd-low jfinite cartan-three gd-hook height42 mixed-low; do
    shasum -a 256 -c "$file.sha256"
done
if [ "$#" -gt 0 ]; then
    manifest="$PWD/c1-bank.sha256"
    (cd "$1"; shasum -a 256 -c "$manifest")
fi
