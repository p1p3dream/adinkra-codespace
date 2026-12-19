#!/bin/sh
set -eu
cd "$(dirname "$0")"
R=/Users/brandon/code/adinkra-codespace
exec ./target/release/p05-second-scalar-exact "$R/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin" /private/tmp/p05-117-highest.dICxVc/D_eta-single117-equation.json.gz "$R/docs/11d-offshell-work/P05/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json" "$R/$(cat /private/tmp/p05-fifth-archive.path)" "$@"
