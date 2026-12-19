# Excited 84 formal vacuum transport

These four grade archives contain the production formal vacuum transport for the 46 marked 3003 directions. The compiler is the unchanged [1144 geometry binary source](../p05_117_bottom1144_poles_20261209/geometry.rs), run only on the new 3003 input TSVs. The archived 128 anchor and ordered compact orbit are inherited. The 432 directions use at most one native noncompact derivative; the geometric center is marked by the existing epsilon, not absorbed into the coefficient. No physical seed, pole or old matrix is used here.

The independent inverse reducer works in the opposite direction: lift left-mask coefficients to signed geometric compact orbit vectors, apply the literal geometric action to each derivative, check zero compact-128 leakage in the derivative sum, and compare the resulting full sparse geometric vector for every input mask/rail. It verifies the actual 3003 files, not merely the anchor.

To replay without any evaluations, from the repository root:
```sh
P=docs/11d-offshell-work/P05
D="$P/p05_117_excited84_transport_20261209"
H="$P/p05_117_excited84_hom_frame_20261209/archives"
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
A="$P/p05_117_spinor1408_vacuum_transport_20261209/transport.log"
X=$(mktemp -d)
mkdir "$X/native"
for j in 1 3 5 7; do
  mkdir "$X/j$j"
  tar -xf "$D/j$j-transport.tar.gz" -C "$X/j$j"
  tar -xf "$H/j$j-marked-native.tar.gz" -C "$X/native"
done
CARGO_TARGET_DIR="$X/build" cargo build --release --offline --locked --manifest-path "$D/Cargo.toml"
"$X/build/release/inverse_transport" "$G" "$A" "$X/native" "$X"
(cd "$D" && shasum -a256 -c SHA256SUMS)
```
