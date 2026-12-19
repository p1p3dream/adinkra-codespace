#!/bin/bash
set -euo pipefail
Q="$1"; prior=/tmp/fk-Maxwell-degree31.OeahQ6
id=$(<target.pid)
while ! test -s target-mod257/metric-target.mod257.json; do
  s=$(ps -p "$id" -o stat= || :)
  if [ -z "$s" ] || [[ "$s" == Z* ]]; then echo "Target job terminated before producing a receipt"; exit 2; fi
  sleep 8
done
test -f transport.done
python3 - <<'PY'
import json
z=json.load(open('metric-packet-layout/metric-packet-layout.json'))
assert not z['A3_quotient'] and not z['psi_quotient']
PY
for p in 1 2 3 4 5 6 7 8 9; do
  g=$((33-2*p))
  python3 -u scripts/run_frozen_Maxwell_metric_packet.py gpu "$prior" "$Q/Maxwell-full-exact/weighted-rows.npz" metric-packet-layout "H$g" "staged/p$p"
done
python3 -u scripts/run_frozen_Maxwell_metric_packet.py join staged target-mod257 metric-rank
n=$(python3 -c 'import json;print(json.load(open("metric-rank/matrix.json"))["nonzero_rows"])')
FK_RANK_PIVOTS=1 "$Q/H23-frames/rank353" 423 "$n" metric-rank/operator.u16c 1 > metric-rank/operator.log
FK_RANK_PIVOTS=1 "$Q/H23-frames/rank353" 424 "$n" metric-rank/with-target.u16c 1 > metric-rank/with-target.log
python3 -u scripts/run_frozen_Maxwell_metric_packet.py seal metric-rank
