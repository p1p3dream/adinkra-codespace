#!/usr/bin/env bash
set -euo pipefail
base="$1"; g28="$2"; g30="$3"; tail_dir="$4"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
p=$(cat "$tail_dir/reverse-tail.pid")
while ! compgen -G "$tail_dir/publication-*.sha256" >/dev/null; do
    if ! s=$(ps -p "$p" -o stat=) || [[ -z "$s" || "$s" == Z* ]]; then
        compgen -G "$tail_dir/publication-*.sha256" >/dev/null || exit 2
        break
    fi
    sleep 30
done
sha256sum -c rank-published.sha256
exec python3 -u watch_with_reverse_tail.py "$base/publication-overlay" "$base" \
    /dev/shm/fk-canonical-B5-adapter.3JfXuo/audit/ref rank-published \
    covariant-prefix-0-26-plus-native-29.json reports-with-tail --owner 39315 --poll 27 \
    --replacement /dev/shm/fk-canonical-B5-corrected.XYVyU4 \
    --replacement /dev/shm/fk-canonical-B5-adapter.3JfXuo/fast \
    --private "28:$g28" --private "29:$base/native-full-g29.uG6386En" --private "30:$g30" --tail-root "$tail_dir"
