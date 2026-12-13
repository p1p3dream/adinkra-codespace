# Twenty marked standalone-117 1144 source intertwiners

Source-only. No physical seed, evaluator, terminal, or GPU was used here.

## Highest systems and basis

In the common D5 split order (X_1,\ldots,X_5,Y_1,\ldots,Y_5), the actual native creator half is the odd exterior spin half (16 odd five-bit spin masks in increasing numeric order), not an inferred even degree-one bridge from the equivalent exterior square. Geo indices 0 and 1 denote the even/odd abstract spin label halves of the gamma-traceless two-vector-spinor. The anchored native conversion verifies they become geometric (Gamma(p)/(2c)) eigenvalues +1 and −1, respectively.

For each of the four creator degrees, two geometric sheets and three Weyl restriction components, enumerate the prescribed weight in (Lambda^j(C)\otimes\Lambda^2(W)\otimes S_{geom}). The six blocks of equations are the literal gamma trace and all five total simple raising roots. `exact-split-actions.json` exports both **exact** simple root orders and signs with the gamma contraction, including 40 one-creator terms, 8720 ambient geometric terms and 1440 trace terms. The exterior creator action is the ordinary ordered derivation of the one-body matrix with the two Koszul position signs. Its exact generator implementation reuses the qualified [split D5 source frame](../p05_117_spinor1408_hom_frame_20261209/README.md). The marked [root audit](../p05_117_bottom1144_marked_frame_20261209/native-root-audit.json) independently verifies all actual ten root labels and their Cliffords.

The [archived signed Weyl character](../p05_117_generic_bottom_characters_20261209/results.txt) fixes the characteristic-zero nullity in every sector. A pivot block of exactly the complementary rank, with unit determinant at 65521, fixes a free-coordinate chart of the **actual split rational kernel**. The basis is uniquely specified by that pivot block and a standard free coordinate vector: over the local ring invert the indicated ordered original minor and use the corresponding free column. The remaining rows vanish there because the characteristic-zero rank is already the certified pivot size. The serialized sparse entries are its modulo-65521 reductions, not rational reconstructions. Every serialized vector passes every modular equation, and its free-coordinate subvector is checked literally. Empty sectors are included among the 24 cases.

| Degree | Number of basis maps |
|---:|---:|
| 1 | 2 |
| 3 | 5 |
| 5 | 6 |
| 7 | 7 |

`split-highest-bases.tar.gz` SHA-256 fd69983f8de3081027fd42cca1b7dac5d38d8d2f50930abc4f487b45fcc4c232 contains all highest pivot blocks, ordered column coordinates, sparse unit-free basis vectors, source index lists and checksums. IDs are `j{degree}-g{geometry}-s{source_kind}-k{local_index}`.

## Marked native geometry

Apply the exact [marked Weyl lowering words](../p05_117_bottom1144_marked_frame_20261209/marked-vstar.json), then the independently signed odd one-creator bridge with the archived (cT) factor once per creator and the calibrated split vector/spin conversion. Keep the marked normalizations for the three `770/320/54` top vectors. All 483648 resulting nonzero native geometry entries were checked for gamma trace, (p)-transversality and output geometry chirality. The marked evaluation has source-geometry ranks 2, 5, 6 and 7 modulo 65521 by a separate sparse elimination (`marked-native-rank.json`). This is not rank on pole rows.

`marked-native-geometry.tar.gz` SHA-256 eb22748d26218ff9f19c032377543f34952dc8a3b05dd6a76000b8f10f602704 includes `j{1,3,5,7}-native.tsv`, source receipts and checksums. Each row is `map_id epsilon pair_mask a b spin residue`, tab-separated. Here `pair_mask` is the general odd wedge mask. The entries are **before** the geometry-to-vacuum transport and center projection, not a derivative or terminal stencil.

## Independent reverse-vacuum transport audit

`inverse_transport.rs` takes the actual four production transport matrices and inverts them rather than rerunning their forward reducer. Inherit the calibrated degree-one 128 vacuum anchor (A_\epsilon(128)), its signed highest (H_\epsilon), and the established (epsilon) assignment. Build the reverse compact orbit by propagating the physical left masks and the two signed geometric vectors together, with elimination driven by physical mask coordinates. Check every dependent compact relation. For each actual ((id,\epsilon,mask)), invert the left compact vector separately for identity and each native derivative. Apply the literal geometric forward action (L(e_a,n)) to each derivative vector (the Lie action, not a transpose). Their sum must have zero compact-128 leakage by (n)-contraction, and the reconstructed total must match every signed geometry coefficient. This checks the geometry-to-formal-vacuum operator; it does not apply the actual seed or redo a physical row.

[Audit receipt](inverse-transport-audit.json) SHA-256 75da419538436a76c1fa4c23ca8f16e023438e820861dcd8f6f4f92ad7a1fdc3 pins all four inputs and production outputs. In 4.54 seconds the independent reducer recovered all 38864 actual mask/rails and all 483648 nonzero geometry entries, with both signs kept separate. The generic calibrated anchor is inherited; the full reverse check on these actual 1144 maps is new.

## Replay

```sh
P=docs/11d-offshell-work/P05
D="$P/p05_117_bottom1144_hom_frame_20261209"
X=$(mktemp -d)
mkdir "$X/highest" "$X/native"
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
cargo build --offline --release --manifest-path "$D/Cargo.toml" --bins
B="$D/target/release"
"$B/highest" "$P/p05_117_generic_bottom_characters_20261209/results.txt" "$X/highest" > "$X/index.jsonl"
for j in 1 3 5 7; do jq -c --argjson j "$j" 'select(.degree==$j)' "$X/index.jsonl" > "$X/highest/j$j-index.jsonl"; done
"$B/highest" --native \
  "$P/p05_117_bottom1144_marked_frame_20261209/marked-vstar.json" \
  "$P/p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json" \
  "$P/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json" \
  "$G" "$X/highest" "$X/native"
"$B/native_rank" "$X/native"
"$B/inverse_transport" "$G" "$P/p05_117_spinor1408_vacuum_transport_20261209/transport.log" \
  "$X/native" /private/tmp/p05-1144-pole.7IBry7ZD
```

The last path is needed only for the read-only inverse audit. It opens exactly the four transport TSVs, pinned by SHA, and no seed or scalar files. The highest and geometry archives can instead be unpacked into private directories and hash-verified against each bundled manifest.
