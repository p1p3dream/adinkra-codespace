# Degree-four and degree-twelve 1408 highest source frame

[Final checkpoints](final-checkpoints/) contain all 32 characteristic-zero
highest-space cases. Each selected charge sheet has 13 maps in each degree:
four 560 inputs to each signed geometry, and 144 multiplicities two and
three. The two charge conventions are alternatives, not 26 maps in a
fixed degree and sheet. The degree-12 vectors below are an independent
frame, not yet matched to degree 4 by a native deck intertwiner.

The split model, source projections and signed lowering words are reused
from the [degree-two frame](../p05_117_spinor1408_hom_frame_20261209/README.md).
The grade-four charge keys are occupied positions; grade-twelve charge
keys are four holes with the signed exterior-volume complement.
The code acts directly on the 12 occupied spin labels before returning
to signed hole labels. All equations are literal simple raises plus
geometric gamma trace. The sparse residues provide unit minor rows,
columns and pivots at 65521. Exact character multiplicities give the
rank upper bound, and independently the equality of the rank and
nullity was proved by substitution of each reconstructed rational
vector into every unreduced equation. The free coordinates are distinct
unit coordinate vectors. All 52 exact vectors were recovered in at most
three prime passes. Each is evaluated at the abstract marked v* by
independently reconstructed source PBW words, with gamma trace rechecked.
Restore the common c in the 560-source frames before native evaluation.

The largest matrix is 8070 by 3310 by row count; the largest column
count is 3319 (8042 rows), and no modular pass exceeds 6,278,295 sparse
field updates. On the positive sheet, grade-four v* has 53,028 nonzero
abstract coefficient terms in 10,811 map/quartet groups; PBW evaluation
takes 298,533 sparse root moves. Grade twelve respectively has 51,700,
10,291 and 296,373. These are counts after exact cancellations.
An export has at most 1820 native quartet masks per map. Once the
single-creator bridge is qualified, direct sparse exterior composition
cost is bounded by 18 times the sum of the quartet-image supports
over the exact grade-four v* terms (18 from the ambient vector and
spin columns; count before their cancellations). A full-support
bridge would give an overly loose 1,737,197,280 product-update cap,
so price the actual quartet supports before dispatching transport.

## Native creator lift

The fixed positive native creator graph is the image of the abstract odd
half spin. Restricting the 45 literal native generators to that graph
gives a monomial rank-16 bridge T. Both abstract halves were tried;
only the odd half works. All 160 signed simple-generator column tests
pass. The archived pair convention on this half equals wedge²(cT)
column by column; all 120 checks pass. Thus the exact native quartet
map is wedge⁴(T), and all 3640 alternate partition tests agree.

[vstar-native-thirteen.json](vstar-native-thirteen.json) holds the
13 normalized native geometric maps, the degree-one bridge, and
input digests. Export took 187,656 pre-cancellation product updates.
Each map contains quartets with quartet_mask, epsilon, and entries
in the same normalized geometry schema as the degree-two frame.

The even-half j2 converter has no literal degree-one lift: all pairs
from quartet (0,3,5,9) map to singleton masks containing bit 8, so
all its quartic products vanish. This does not imply failure of
degree-two equivariance. The two exterior squares are equivalent
120s, and Ward independently checked all 45×120 actual generator
commutations modulo 65521. The [odd alternative](vstar-native-eight-odd.json)
uses the degree-one lift, and is not another eight-dimensional summand.

[grade6-8-price.json](grade6-8-price.json) counts actual sparse inputs:
j6 has 12 expected highest directions (max 11,942 columns, 31,723
rows and 97,871 nonzeros); j8 has 10 (max 17,960 columns, 48,983
rows and 153,760 nonzeros). A monomial creator map causes no exterior
support blowup. These were source-only runs.

## Replay

From the repository root:

    p=docs/11d-offshell-work/P05
    d="$p/p05_117_spinor1408_hom4_frame_20261209"
    h="$p/p05_117_spinor1408_hom_frame_20261209"
    t="$p/p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120"
    scratch=$(mktemp -d)
    export CARGO_TARGET_DIR="$scratch/target"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin p05-source-audit -- "$p/p05_117_generic_bottom_characters_20261209/results.txt" "$scratch/receipts"
    diff -qr "$scratch/receipts" "$d/final-checkpoints"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin quartet -- "$t/pair-exact-and-modular.tsv" "$h/vstar-native-eight.json" "$d/final-checkpoints" "$t/literal-root-controls.tsv" > "$scratch/native13.json"
    cmp "$scratch/native13.json" "$d/vstar-native-thirteen.json"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin odd_j2 -- "$h/frame.json" results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin "$d/vstar-native-thirteen.json" > "$scratch/native8.json"
    cmp "$scratch/native8.json" "$d/vstar-native-eight-odd.json"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin price68 -- "$p/p05_117_generic_bottom_characters_20261209/results.txt" > "$scratch/price.json"
    cmp "$scratch/price.json" "$d/grade6-8-price.json"
    (cd "$d" && shasum -a 256 -c SHA256SUMS)

## Complete grade-six frame

The four [grade-six checkpoints](grade6-checkpoints/) encode 3, 2, 5,
and 2 highest vectors for g0/560, g0/144, g1/560, and g1/144,
respectively. Each includes ordered original row and column labels
with their nonzero pivot residues. In this order the pivot product
is the corresponding minor determinant modulo 65521. The exact
character gives the opposing rank bound. Inverting the same minor
over the prime-local coefficient ring fixes each highest vector by
its unit free-coordinate vector; all other rows vanish by the
characteristic-zero rank equality. The recorded modular basis is its
reduction, not a claimed rational reconstruction. Every unreduced
modular equation, source PBW reconstruction, and probe gamma trace
is checked. The odd monomial creator bridge is applied directly in
degree six, including the factor c on each individual creator.

The combined [native handoff](vstar-native-twelve-j6.json) has 528,218
nonzero residues. The entry strings are adapter fields for residues
modulo 65521 with c=41224, not exact characteristic-zero fractions.
The heaviest sparse solve uses 547,549 field updates; peak live
matrix storage is 104,994 nonzeros across the four cases. No grade
eight solve or physical inputs were involved.

    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin grade6 -- "$d/grade6-8-price.json" "$d/vstar-native-thirteen.json" "$h/vstar-native-eight.json" "$scratch/j6"
    diff -qr "$scratch/j6" "$d/grade6-checkpoints"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin pack6 -- "$scratch/j6" > "$scratch/native12.json"
    cmp "$scratch/native12.json" "$d/vstar-native-twelve-j6.json"
