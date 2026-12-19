#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
base=normalized257
prior=/mnt/data/fk-flat29-literal-bank.rU3Mc9lD
template=$base/complete-template
test "$(df -Pm . | awk 'NR==2{print $4}')" -ge 35000
python3 -u kit/run_frozen_flat_top_bands.py stage fixtures anchor "$prior/stage.npz" "$template"     --test-source literal-sample/geometry-source.npz --field-source 257 --minimum-a 18 --minimum-metric 20
"$prior/compile-routes" "$template"
(
  cd "$template"
  sha256sum A3-routes.bin A3-route-offsets.u64 > routes.sha256
)
stage=$(mktemp -d "$base/audit-routes.XXXXXX")
trap 'rm -f "$stage"/{source-keys.u32,A3-words.u32,B-imag.i32,A3-routes.bin,A3-route-offsets.u64,independent-compile}; rmdir "$stage"' EXIT
for f in source-keys.u32 A3-words.u32 B-imag.i32; do ln "$template/$f" "$stage/$f"; done
g++ -O3 -std=c++17 kit/compile_frozen_Maxwell_weighted_routes.cc -o "$stage/independent-compile"
"$stage/independent-compile" "$stage"
(cd "$stage"; sha256sum -c "$OLDPWD/$template/routes.sha256")
p=$(cat prime-power257.pid)
while s=$(ps -p "$p" -o stat=) && [[ -n $s && $s != Z* ]]; do sleep 8; done
for power in 2 3; do
    jq -e --argjson d "$power" '.digits_verified>=$d' "$base/prime-power-001/prime-power-status.json" >/dev/null
    until [[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge 8500 ]]; do sleep 12; done
    python3 -u kit/verify_frozen_flat_degree4_full_power_cuda.py anchor "$base/prime-power-001"         "$prior" "$template" "$base/full-power-$power" "$base/full-exact-operator" --digits "$power"
    jq -e '.full_literal_residuals_zero' "$base/full-power-$power/full-power-cuda.json" >/dev/null
done
