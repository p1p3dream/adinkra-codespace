#!/usr/bin/env bash
set -euo pipefail
source "$HOME/.cargo/env"
nice -n 16 cargo build --release --features fk-primal-p3 -j 2
bin=target/release/adinkra-codespace
sha256sum "$bin"
export LC_ALL=C
maps="$HOME/adynkra-runs/second-momentum-full-maps-composite-20260824"
"$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-stream 3 "$maps" uncached 0:20 0 4294967296
ADYNKRA_GPU_CACHE_PREPARED_PBW=1 \
"$bin" adynkra-11d-second-momentum-p3-gpu-physical-x5-stream 3 "$maps" cached 0:20 0 4294967296
for kind in leading cubic; do
    cmp "uncached/$kind/$kind-g03-w00000-00020.rows" "cached/$kind/$kind-g03-w00000-00020.rows"
done
echo "byte exact: both 20-word rows"
