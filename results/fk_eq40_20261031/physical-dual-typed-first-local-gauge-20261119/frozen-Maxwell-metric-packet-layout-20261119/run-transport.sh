#!/bin/bash
set -euo pipefail
g="../rns-H21-projection/project-rns"
for block in H31 H29 H27 H25 H23 H21 H19 H17; do
  for p in "$block"/H[0-3]; do
    mkdir -p "$p/anchor"
    mapfile -t a < <(python3 -c 'import json,sys; print("\n".join(w["modular"] for w in json.load(open(sys.argv[1]))["selected"]))' "$p/device-selection.json")
    for j in "${!a[@]}"; do a[j]="$p/${a[j]}"; done
    /usr/bin/time -f %e -o "$p/transfer.wall" "$g" --transport 21 "$p/short.transport.plan" "$p/anchor" "${a[@]}" >"$p/transfer.jsonl"
  done
done
touch transport.done
