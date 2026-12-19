#!/usr/bin/env bash
# Start the adoption-aware observer only after the old read-only observer exits.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-g28-handoff.* && $# == 4 ]]
readonly base="$1" g28="$2" g30="$3" owner="$4"
readonly prior="$base/covariant-publication-join-v2"
readonly old="$(cat "$prior/observer.pid")"
[[ "$old" =~ ^[0-9]+$ && "$owner" =~ ^[0-9]+$ ]]
owned() {
    local pid="$1"
    [[ -r "/proc/$pid/stat" ]] && ps -p "$pid" -o stat= | grep -Eq '^[^ZX ]'
}
start_ticks=""
if owned "$old"; then start_ticks=$(awk '{print $22}' "/proc/$old/stat"); fi
while [[ -n "$start_ticks" ]] && owned "$old" &&
    [[ "$(awk '{print $22}' "/proc/$old/stat")" = "$start_ticks" ]]; do
    sleep 10
done
owned "$owner"
(cd "$prior"; sha256sum -c rank-published.sha256)
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
exec python3 -u watch_canonical_primal_publications.py "$base/publication-overlay" "$base" \
    /dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref "$prior/rank-published" \
    "$prior/covariant-prefix-0-26-plus-native-29.json" reports-adoption-safe --owner "$owner" --poll 22 \
    --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
    --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
    --private "28:$g28" --private "29:$base/native-full-g29.uG6386En" --private "30:$g30"
