#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c inputs.sha256 decision.sha256 audit.sha256 vertex-inputs.sha256 vertex.sha256 vertex-audit.sha256
for stem in scalar_normal_pair scalar_opposite_ward; do
  hash=$(shasum -a 256 "../../p05_full32_${stem}-20261203.json" | cut -c1-64)
  grep -qF "$hash" ../../p05_full32_unramified_fock_ward-20261203.json
done
if [ "${1:-}" = "--local-controls" ]; then
  d=$(mktemp -d)
  trap 'rm -f "$d/bin" "$d/log"; rmdir "$d"' EXIT
  for stem in normal normal_audit budget origin vertex_audit controls; do
    rustc --edition=2021 -C overflow-checks=yes -O "$stem.rs" -o "$d/bin"
    "$d/bin" > "$d/log"
    cmp "$stem.log" "$d/log"
  done
fi
