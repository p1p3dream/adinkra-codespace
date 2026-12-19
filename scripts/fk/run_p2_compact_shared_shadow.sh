#!/usr/bin/env bash
# Validate the compact three-prime leading stream without using a live output root.
set -euo pipefail
[[ "$PWD" = /mnt/data/fk-p2-compact-shared.* ]]
readonly earlier="$1" reference="$2" maps="$3"
[[ "$earlier" = /mnt/data/fk-p2-g27-fused.* && "$reference" = /mnt/data/fk-p3-g27-native-resume.* ]]
readonly bin="$PWD/target/release/adinkra-codespace"
live_pid() { ps -p "$(cat "$1")" -o stat= | grep -Evq '^Z'; }
free_mib() { nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' '; }
for _ in $(seq 1 90); do
  if grep -q 'Finished ' build.log; then break; fi
  live_pid build.pid
  sleep 2
done
grep -q 'Finished ' build.log
export TMPDIR="$PWD/tmp" CARGO_BUILD_JOBS=4 LC_ALL=C
"$HOME/.cargo/bin/cargo" build --offline --release --features fk-primal-p3 > locked-build.log 2>&1
test -x "$bin"
test -f canary-verified_utc
sha256sum cuda/fk*hook* cuda/fk_quadratic_compact_shared_canary.cu > final-source.sha256
sha256sum "$bin" > binary.sha256
export ADYNKRA_GPU_SPARSE_LEADING_HOOK=3
test "$(free_mib)" -ge 7500
"$bin" adynkra-11d-second-momentum-p3-gpu-leading-stream 0 "$maps" smoke all 0 4294967296 > smoke.log 2>&1
python3 - <<'PY'
from pathlib import Path
from check_primal_cubic_stream_replay import load_shard
p = Path("smoke/leading-g00-w00000-00006.json")
x, rows = load_shard(p, "leading")
assert rows.size == 152064
assert x["ordinals"] == [0] and x["raw_terms_by_lane"] == [48048]
assert x["rows_sha256"] == "3af7525b6581da79c8021bb12edbdc0d28b6be132be6f93ba098ce252b435d5e"
assert x["plan_sha256"] == "dbf9090328db81486dd3f2c158591f97fba3673bb44bdbc12c09c72ee24dff6e"
assert x["source_sha256_by_lane"] == ["8830c206732b508c7f9ac6342a8f39e2fffc50c022151c32b8dfa4e1d151d00b"]
PY
date -u +%FT%TZ > smoke-verified_utc
# Do not run another high-throughput shadow while the earlier versions have
# the GPU. The two original production groups are not controlled here.
ready() {
  ! live_pid "$earlier/replay.pid" && ! live_pid "$earlier/control.pid" &&
    { [[ ! -f "$earlier/sparse.pid" ]] || ! live_pid "$earlier/sparse.pid"; } &&
    [[ $(free_mib) -ge 10000 ]]
}
for _ in $(seq 1 120); do
  if ready; then break; fi
  sleep 5
done
ready
(cd "$reference"; sha256sum -c receipt.sha256)
"$bin" adynkra-11d-second-momentum-p3-gpu-leading-stream 27 "$maps" range 134:136 0 4294967296 > range.log 2>&1 &
pid=$!
echo "$pid" > range.pid
wait "$pid"
shard=range/leading-g27-w00134-00136.json
python3 verify_canonical_p2_fused_range.py "$shard" "$reference/snapshot" "$reference/fast_native" \
  "$reference/resume-parity.json" > verified-range.json.tmp
mv verified-range.json.tmp verified-range.json
sha256sum verified-range.json "$shard" range/leading-g27-w00134-00136.rows > verified-range.sha256
date -u +%FT%TZ > range-verified_utc
