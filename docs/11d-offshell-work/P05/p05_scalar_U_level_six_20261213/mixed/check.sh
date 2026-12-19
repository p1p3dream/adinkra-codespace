#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c inputs.sha256 decision.sha256 audit.sha256
d=$(mktemp -d)
trap 'rm -f "$d/test" "$d/log"; rmdir "$d"' EXIT
for f in reflect filtration wave_audit sieve inventory independent; do
 rustc --edition=2021 -C overflow-checks=yes -O "$f.rs" -o "$d/test"
 "$d/test" > "$d/log"
 cmp "$d/log" "$f.log"
 echo "$f verified"
done
