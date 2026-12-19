# First-excited 84: 46 D5 source directions

Source only. The generic B5 3003 restricts to D5 branches 120, 210, 945 and 1728. The independently computed integer character in [source preflight](../p05_117_excited84_source_preflight_20261209/roster.log) gives low grades 1, 3, 5 and 7 with 4, 12, 16 and 14 directions. The complementary grades 15, 13, 11 and 9 are deck mates, not separately counted. This does not infer a physical pole rank or matched occurrence.

The solver uses the archived signed split actions in order X1..X5,Y1..Y5 with the odd abstract 5-bit creator slots. The equations are the literal gamma trace and all five simple raises. Each system records the selected original row/column positions and nonzero unit determinant modulo 65521. Character nullity supplies the characteristic-zero rank upper bound, so these unit minors certify rank equality and the canonical local-characteristic-zero lifts with identity free coordinates. Every stored sparse reduction satisfies all original modular equations. No claim of a rational numerator/denominator representation for individual stored residues is needed. See price.jsonl and the grade index files for rectangle bounds and IDs.

The exact [marked atlas](../p05_117_excited84_marked_frame_20261209/marked-vstar.json) supplies all four branch normalizations. The compiler applies its simple-root words chronologically, then converts via calibrated split vector/spin and archived signed odd one-creator columns (factor c once per creator). Every output mask passes native gamma trace, p-contraction and geometric chirality checks. Independent column elimination checks source geometry ranks 4/12/16/14; it is not a physical rank test. Records tabulate map_id, epsilon, pair_mask, a, b, spin, residue. Here pair_mask is an odd exterior mask; epsilon marks Gamma(p)/(2c). These are before geometry-to-vacuum conversion and center projection. No seed is opened.

## Replay from repository root

```sh
P=docs/11d-offshell-work/P05
D="$P/p05_117_excited84_hom_frame_20261209"
X=$(mktemp -d)
mkdir "$X/native"
cargo build --offline --release --manifest-path "$D/Cargo.toml" --bins
B="$D/target/release"
C="$P/p05_117_excited84_source_preflight_20261209/roster.log"
P05_PRICE_ONLY=1 "$B/highest" "$C" "$X" > "$X/price.jsonl"
for j in 1 3 5 7; do
  "$B/highest" "$C" "$X" "$j" > "$X/j$j-index.jsonl"
done
"$B/highest" --native \
  "$P/p05_117_excited84_marked_frame_20261209/marked-vstar.json" \
  "$P/p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json" \
  "$P/p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json" \
  results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin "$X" "$X/native"
"$B/native_rank" "$X/native"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```
