#!/bin/sh
set -eu
cd "$(dirname "$0")"
file=eight-support.sha256
while [ "$file" != seven-audit.sha256 ]; do
  shasum -a 256 -c "$file"
  file=$(awk 'NR==1{print $2}' "$file")
  case "$file" in seven-*.sha256) ;; *) exit 1;; esac
done
sh check-seven-audit.sh
