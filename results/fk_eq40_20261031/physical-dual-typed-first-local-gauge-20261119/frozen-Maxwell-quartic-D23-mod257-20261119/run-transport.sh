#!/bin/bash
set -euo pipefail
for slot in H0 H1 H2 H3; do
  mkdir -p "$slot/long-check" "$slot/short-check" "$slot/anchor"
  p="$slot/000.mod.plan"
  for kind in short long; do
    bits=22; [ "$kind" = short ] || bits=23
    ./project-transport-v2 --transport "$bits" "$slot/$kind.transport.plan" "$slot/$kind-check" "$p" > "$slot/$kind-check/control.json"
  done
  cmp "$slot/long-check/000.mod.anchor.bin" "$slot/short-check/000.mod.anchor.bin"
  sha256sum "$slot/"{long,short}-check/000.mod.anchor.bin
done
touch control.done
for slot in H0 H1 H2 H3; do
  mapfile -t plans < <(python3 -c 'import json,sys; print("\n".join(x["modular"] for x in json.load(open(sys.argv[1]))["selected"]))' "$slot/device-selection.json")
  for i in "${!plans[@]}"; do plans[i]="$slot/${plans[i]}"; done
  /usr/bin/time -f %e -o "$slot/transfer.wall" ./project-transport-v2 --transport 22 "$slot/short.transport.plan" "$slot/anchor" "${plans[@]}" > "$slot/transfer.jsonl"
done
touch transfer.done
