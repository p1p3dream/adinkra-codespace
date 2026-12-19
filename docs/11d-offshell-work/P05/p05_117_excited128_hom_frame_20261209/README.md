# Excited 128 (10240) highest-direction frame

The independent integer character roster, pinned at 4a4eb7206ec44aea834dcd632601c058ae0d0ca8dec6c86b944383d6aa8c479d, gives 2, 14, 27 and 33 low directions in degrees 0, 2, 4 and 6. Degree 8 uses the marked geometry half g0, giving 17 additional directions, without duplicating the deck-reflected mate. The 72 systems include zero cases. Every rank is `columns − character nullity`; the pivot-order determinant is nonzero mod 65521 and the canonical free-coordinate vector for each direction satisfies every original row. The independent characteristic-zero rank upper bound and the unit minor give exact local-characteristic-zero lifts of the stored modular reductions. These are highest systems, not marked-source evaluation, not a deck sign audit, and not physical pole matrices.

The chart uses the same signed chronological simple roots, split order X1..X5,Y1..Y5 and physical odd abstract five-bit creator slots as the earlier highest source frames. Geometry g0/g1 and source fifth-weight sign are independent labels. IDs are `j{degree}-g{geometry}-s{dimension}{p|m}-k{index}`, with p/m the sign of the fifth doubled source weight. The JSON includes `source_last_weight` separately. Coordinates are `[creator_mask,a,b,geometric_spin_mask]` with a<b. The nonzero highest vectors are stored with identity free coordinates. The largest priced sector has 17,960 columns, 48,983 rows and 153,760 sparse entries. All passed under the 2,000,000 active entries and 100,000,000 update caps.

Replay from repository root, without a seed:
```sh
P=docs/11d-offshell-work/P05
D="$P/p05_117_excited128_hom_frame_20261209"
C="$P/p05_117_excited128_source_preflight_20261209/roster.log"
X=$(mktemp -d)
CARGO_TARGET_DIR="$X/build" cargo build --release --offline --locked --manifest-path "$D/Cargo.toml"
P05_PRICE_ONLY=1 "$X/build/release/highest" "$C" "$X" > "$X/price.jsonl"
for j in 0 2 4 6 8; do
  "$X/build/release/highest" "$C" "$X" "$j" > "$X/j$j-index.jsonl"
done
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```
