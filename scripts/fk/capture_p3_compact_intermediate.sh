#!/usr/bin/env bash
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p2-compact-integrated.* ]]
watch() {
  local label="$1" here="group27/$1"
  local ev="$here/jobs/p3-g27-mp012/events.jsonl"
  for _ in $(seq 1 800); do
    if test -f "$ev" && grep -Fq '"next_word_ordinal":135' "$ev"; then
      python3 snapshot_live_canonical_p3.py "$here" "intermediate-$label" --group 27 \
        --worker-pid "$(cat "$here/worker.pid")" > "intermediate-$label.log"
      test "$(jq -r '.next_word' "intermediate-$label/snapshot-receipt.json")" -eq 135
      return
    fi
    ps -p "$(cat control.pid)" -o stat= | grep -Evq '^Z' || return 2
    sleep 0.25
  done
  return 2
}
watch fast2
watch base2
python3 verify_p3_compact_intermediate.py intermediate-base2 intermediate-fast2 27 135 > intermediate-parity.json.tmp
mv intermediate-parity.json.tmp intermediate-parity.json
sha256sum intermediate-parity.json > intermediate-parity.sha256
