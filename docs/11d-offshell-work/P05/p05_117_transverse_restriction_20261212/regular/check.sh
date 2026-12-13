#!/bin/sh
set -eu
cd "$(dirname "$0")"
(cd .. && for f in decision.sha256 audit.sha256 INPUTS.sha256; do shasum -a 256 -c "$f"; done)
(cd ../garden && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256)
t=$(mktemp -d)
for p in trace polynomial; do
 rustc -O --edition=2021 -C overflow-checks=yes "$p.rs" -o "$t/$p"
 "$t/$p" > "$t/$p.log"
 if test -f "$p.log"; then cmp "$p.log" "$t/$p.log"; else cp "$t/$p.log" "$p.log"; fi
 cat "$p.log"
done
