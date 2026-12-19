#!/bin/sh
# From the repository root. Arguments are angular node numbers (0..80).
set -eu
p=docs/11d-offshell-work/P05
dir="$p/p05_117_overlap_second_normal_channel_20261209/scalar"
: "${CARGO_TARGET_DIR:=/private/tmp/p05-second-general-build}"
export CARGO_TARGET_DIR
cargo build --quiet --release --locked --offline --manifest-path "$dir/Cargo.toml" --bin p05-second-scalar-l44
exec "$CARGO_TARGET_DIR/release/p05-second-scalar-l44" results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin "$p/p05_117_vertex_exact_thresholds_20261209/D_eta-single117-equation.json.gz" "$p/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json" "$@"
