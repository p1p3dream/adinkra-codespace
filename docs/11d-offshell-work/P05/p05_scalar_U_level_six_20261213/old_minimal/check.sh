#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c inputs.sha256 decision.sha256 audit.sha256
if [ "${1:-}" = "--replay" ]; then
  d=$(mktemp -d)
  trap 'rm -f "$d/check" "$d/out"; rmdir "$d"' EXIT
  for f in old component_det reference; do
    rustc --edition 2021 -O -C overflow-checks=yes "$f.rs" -o "$d/check"
    "$d/check" > "$d/out"
    cmp "$d/out" "$f.log"
  done
fi
