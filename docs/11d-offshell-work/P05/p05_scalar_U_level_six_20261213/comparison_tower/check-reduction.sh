#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in top17160 mixed-results moving second slice3520 pencil scalar-jet reduction; do
    shasum -a 256 -c "$f.sha256"
done
