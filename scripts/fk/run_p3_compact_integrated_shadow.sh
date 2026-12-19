#!/usr/bin/env bash
# Compare the old and new leading contractions in the same producer and checkpoint ABI.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p2-compact-integrated.* ]]
readonly native27="$1" native23="$2" maps="$3"
[[ "$native27" = /mnt/data/fk-p3-g27-native-resume.* && "$native23" = /mnt/data/fk-p3-i128-worker.* ]]
readonly bin="$PWD/target/release/adinkra-codespace"
for _ in $(seq 1 120); do
  grep -q 'Finished ' build.log && break
  ps -p "$(cat build.pid)" -o stat= | grep -Evq '^Z'
  sleep 2
done
grep -q 'Finished ' build.log
test -x "$bin"
sha256sum "$bin" > binary.sha256
(cd "$native27"; sha256sum -c receipt.sha256)
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_FAST_RAW_ACCOUNTING=0
export ADYNKRA_P3_GPU_I128_PACK=0 ADYNKRA_P3_CANARY_MAX_WORDS=2
unset ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK

run() {
  local group="$1" label="$2" compact="$3" here="$4" rc=0
  local free
  free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
  test "$free" -ge 9500
  mkdir "$here/$label"
  cp -a "$here/snapshot/." "$here/$label/"
  export ADYNKRA_P3_COMPACT_LEADING="$compact"
  "$bin" adynkra-11d-second-momentum-p3-gpu-three-prime-worker "$group" "$maps" \
    "$PWD/$here/$label" 0 10737418240 > "$here/$label/outer.log" 2>&1 &
  local pid=$!
  echo "$pid" > "$here/$label/worker.pid"
  printf '%s %s %s %s\n' "$(date -u +%FT%TZ)" "$group" "$label" "$pid" >> workers.log
  wait "$pid" || rc=$?
  echo "$rc" > "$here/$label/worker.exit"
  if ! grep -q 'intentional p3 three-prime stop after durable checkpoint' "$here/$label/outer.log"; then
    tail -8 "$here/$label/outer.log" >&2
    return 2
  fi
}

prepare() {
  local anchor="$1" here="$2"
  mkdir "$here"
  cp -a "$anchor/snapshot" "$here/"
}

publish() {
  local here="$1" output="$2"; shift 2
  python3 verify_p3_compact_integrated.py "$here" "$@" > "$here/$output.tmp"
  mv "$here/$output.tmp" "$here/$output"
  (cd "$here"; sha256sum "$output" > "$output.sha256")
}

prepare "$native27" group27
run 27 base1 0 group27
run 27 fast1 1 group27
publish group27 first-pair.json "$native27/resume-parity.json" fast_native 27 base1 fast1
run 27 fast2 1 group27
run 27 base2 0 group27
publish group27 balanced.json "$native27/resume-parity.json" fast_native 27 base1 fast1 fast2 base2

prepare "$native23" group23
run 23 fast1 1 group23
run 23 base1 0 group23
publish group23 second-group.json "$native23/paired.json" base1 23 fast1 base1
date -u +%FT%TZ > finished_utc
