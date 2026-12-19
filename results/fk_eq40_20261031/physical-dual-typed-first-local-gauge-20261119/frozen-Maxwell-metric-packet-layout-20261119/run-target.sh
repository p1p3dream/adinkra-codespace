#!/bin/bash
set -euo pipefail
Q="$1";R="$Q/Maxwell-full-exact";f="$Q/Maxwell-full-packet"; prior=/tmp/fk-Maxwell-degree31.OeahQ6
id=$(<"$R/run.pid")
while :; do
   s=$(ps -p "$id" -o stat= || :)
   if [ -z "$s" ] || [[ "$s" == Z* ]]; then break; fi
   sleep 8
done
python3 -u scripts/run_frozen_Maxwell_metric_target.py "$prior" "$R/weighted-rows.npz" "$R" "$f/rank" selector-routes target-mod257
