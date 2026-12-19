#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh check-reduction.sh
for f in rotation spans mixedpair coverage; do
    shasum -a 256 -c "$f.sha256"
done
