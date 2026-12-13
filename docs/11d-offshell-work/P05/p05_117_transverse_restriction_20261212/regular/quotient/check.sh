#!/bin/sh
set -eu
cd "$(dirname "$0")"
(cd ../gl4 && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
(cd ../../garden && shasum -a 256 -c decision.sha256 && shasum -a 256 -c audit.sha256) >/dev/null
t=$(mktemp -d)
for i in model audit; do
 rustc -C overflow-checks=yes -O --edition=2021 "$i.rs" -o "$t/$i"
 "$t/$i" > "$t/$i.log"
 if test -e "$i.log"; then cmp "$t/$i.log" "$i.log"; else cp "$t/$i.log" "$i.log"; fi
 cat "$i.log"
done
