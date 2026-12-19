#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c decision.sha256 audit.sha256
d=$(mktemp -d)
trap 'rm -f "$d/exe" "$d/out"; rmdir "$d"' EXIT
for f in marker cascade audit massive cliff_audit equivariance symbols symbol_audit garden_control; do
  log=$f
  if [ "$f" = massive ]; then log=checked; fi
  rustc --edition=2021 -C overflow-checks=yes -O "$f.rs" -o "$d/exe"
  "$d/exe" > "$d/out"
  cmp "$log.log" "$d/out"
  printf 'verified %s\n' "$f"
done
