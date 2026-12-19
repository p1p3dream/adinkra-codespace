#!/usr/bin/env bash
# Read-only successor; covers the forward worker and the independent tail.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-g31-forward.* && $# == 6 ]]
readonly base="$1" g28="$2" g30="$3" reverse="$4" control="$5" old_guard="$6"
readonly prior="$base/covariant-publication-join-v2"
readonly old_rank="$(cat "$prior/observer.pid")"
live() {
    local s
    s="$(ps -p "$1" -o stat= || true)"
    [[ -n "$s" && "$s" != Z* && "$s" != X* ]]
}
while ! test -s forward-worker.json; do
    live "$control" || { test -s forward-worker.json; break; }
    sleep 4
done
while live "$old_rank" || live "$old_guard"; do sleep 4; done
readonly forward="$(jq -r '.pid' forward-worker.json)"
readonly reverse_pid="$(cat "$reverse/reverse-tail.pid")" g30_pid="$(cat "$g30/control.pid")"
[[ "$forward" =~ ^[0-9]+$ && "$reverse_pid" =~ ^[0-9]+$ && "$g30_pid" =~ ^[0-9]+$ ]]
(cd "$prior"; sha256sum -c rank-published.sha256)
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
exec python3 -u watch_canonical_primal_publications.py "$base/publication-overlay" "$base" \
    /dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref "$prior/rank-published" \
    "$prior/covariant-prefix-0-26-plus-native-29.json" reports \
    --owner "$forward" --secondary-owner "$g30_pid" --secondary-owner "$reverse_pid" --poll 22 \
    --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
    --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
    --private "28:$g28" --private "29:$base/native-full-g29.uG6386En" --private "30:$g30" \
    --tail-root "$reverse"
