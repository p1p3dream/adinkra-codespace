#!/usr/bin/env bash
set -euo pipefail
p=$(cat normalization257.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 5; done
exec python3 -u kit/pair_frozen_flat_degree4_fields.py normalized257/common-pivots.json     literal-sample literal-sample-257-negative normalized257/plus normalized257/minus normalized257/gaussian
