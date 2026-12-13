# Exact degree-two Spin(10) Hom frame for the 1408 input

This constructs all degree-two intertwiners, not just the one [explicit 144 template](../p05_117_spinor1408_degree2_20261209/README.md). It computes a rank-certified abstract frame over Q(c), c²=−1, its exact values on a marked negative-boost probe, and an exact bridge for the charge-pair factor into the native creator order. It does not evaluate or build the selected geometric vacuum cochain, a physical column, or a pole.

## Highest matrices and rank

Use the split ordered vector frame X1,…,X5,Y1,…,Y5, with (Xi,Yj)=δij. Vector indices are 0 through 9. Spin mask m has doubled weights 1−2m_i; positive chirality is even mask population. Use Γ(Xi)=ι_i and Γ(Yi)=2 e_i wedge. For an orthogonal pair a,b, the simple root in the computational convention acts by R(a,b)v=(b,v)a−(a,v)b, with spin action Γ(a)Γ(b)/2. The positive pairs are (Xi,Yi+1) and (X4,X5); lowers reverse both order and isotropic duals. Convert sign when using the archived J(a,b)=−R(a,b).

Model each geometric 560 by the gamma-trace kernel in Λ²V10⊗Sgeom. Its gamma contraction is onto the opposite-chirality vector-spinor: gamma trace after metric-raised gamma wedge has eigenvalues 8 and 18. The kernel has dimension 45·16−10·16=560 and contains the indicated extreme highest vector, so this is the irreducible geometry, not the whole ambient bivector-spinor. Use the corresponding gamma-traceless vector-spinor for a source 144. In the target ambient exterior-pair tensor bivector-spinor, keep exactly the columns of the prescribed doubled highest D5 weight. Stack geometric gamma trace and the five total raising maps, then eliminate with exact reduced rationals.

| Highest source type on an allowed pair of sheets | Ambient weight columns | Exact rank | Nullity |
|---|---:|---:|---:|
| 560 | 138 | 136 | 2 |
| 144 | 312 | 310 | 2 |

All eight other cases have no weight columns. All 16 counts match the independent [character outputs](../p05_117_generic_bottom_characters_20261209/results.txt) at degree two. On the positive charge sheet, geometric 560+ admits two 560− and two 144+ maps, while geometric 560− admits two 560+ and two 144−. On reversal of the charge sheet, the 144 chiralities switch and the 560 rules do not. A chosen sheet has eight directions across the two geometries. The opposite charge sheet is another convention, not another eight directions in that chart. Pairing degree two with degree fourteen gives eight directions in the rational J-positive sector under the [deck prescription](../p05_117_spinor1408_scaling_20261209/README.md).

[frame.json](frame.json) gives every pivot and exact free-coordinate vector. All highest-kernel equations were checked before reduction and every pivot is a unit at 65521. Each highest vector specifies a unique equivariant map of that source irreducible. No modular rank guess or reconstruction is used.

## Evaluation at the negative-boost compact highest input

Set p²=−4, n²=4, ell=(n−p)/4, n=c(X5−2Y5), and Γ(p)=2c times chirality. A marked abstract probe is v*=ell wedge X1 tensor (|0〉+2|5〉), where |5〉 means bit 4 set. The spinor is in ker Γ(ell), X1 has zero gamma trace on it, and its compact weight is (3,1,1,1)/2. This is the compact highest line of the [pinned detector-normalized probe](../p05_117_spinor1408_input_20261209/README.md). The abstract marking does not fix its overall SQPGATE1 normalization: compare Clifford frames to choose that unit, not a physical scalar.

For φ=i_p v*/p², project the 144s on φ before the gamma-wedge lift. Subtract both lifts from the p-transverse bivector to obtain the 560 inputs. The exported 560 probe vectors omit the common factor c, explicitly indicated in probe_expansions. Each 560 compact input is written in four signed PBW words from its source highest; each 144 in one. Gaussian reconstruction certifies the source expansions, and applying the same words to each target highest vector preserves geometric gamma trace zero. The resulting vstar_frame_without_common_c has keys [creator_mask_1, creator_mask_2, vector_1, vector_2, geom_spin_mask] with exact fraction coefficients. Use the common c factor in the 560 cases only.

## Applying the frame to the selected copy

1. The charge_pair_to_vector_triple object marks the split charge highest [0,24] on the positive sheet and [8,16] on the opposite sheet against X1 wedge X2 wedge X3. Each exact transformation has rank 120 and passes 1,200 simple-raise/lower and basis-column equations. The native_charge_conversion object composes it with the hash-pinned [old exact pair map](../p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120/README.md), using the signed X5=e0+e9/(2c), Y5=e0/2−e9/(4c) convention. It conjugates the old coefficients in the fixed orthogonal source frame on the opposite sheet. Each result sends its highest to native creator mask 3 and has a complete unit rank-120 reduction.
2. For the geometric factor, choose the compact 128 anchor P±P0(w tensor seed), with P±=(1∓cZ)/2 when the positive highest has last doubled coordinate +1. The [vacuum control](../p05_117_spinor1408_scaling_20261209/vacuum-center.md) supplies the nonvanishing and center sign of those branches under the admitted good-prime model. Mark the corresponding abstract geometric compact highest with this anchor. Generate its other abstract coordinates by signed simple-root words and apply the same actual rotation words on the anchor; reduce dependent domain relations before using the result. The degree-two sibling has a [separate compact 432 normalization check](../p05_117_spinor1408_degree2_20261209/README.md) useful here. This frame does not perform that geometric cochain transport or identify an abstract highest with a vacuum scalar.
3. Apply the two native creators in increasing wedge order, carry common probe factors and sheet signs, and use the rational J half-trace with the degree-fourteen mate. This is a recipe, not a pole or an ordinary detector.

## Replay

From the repository root:

    base=docs/11d-offshell-work/P05
    here="$base/p05_117_spinor1408_hom_frame_20261209"
    scratch=$(mktemp -d)
    CARGO_TARGET_DIR="$scratch/target" cargo run --release --locked --offline --manifest-path "$here/Cargo.toml" --bin p05-source-audit -- "$base/p05_117_generic_bottom_characters_20261209/results.txt" "$base/p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120/pair-exact-and-modular.tsv" > "$scratch/frame.json"
    cmp "$here/frame.json" "$scratch/frame.json"

## Normalized native export

[vstar-native-eight.json](vstar-native-eight.json) supplies the eight geometric
tensors at the literal input in the positive charge chart. Each map contains
sorted native creator pair masks. Each pair contains `epsilon` and sorted
entries `[a,b,spin,real_num,c_num,den]` in normalized SQPGATE1 ambient vector
slots and native spin labels. Coefficients are exactly
`(real_num+c_num*c)/den` over Q(c), c²=−1. The common c in the 560-source
branches is already applied. Use `Z=−epsilon*c`, hence center projector
`(1+epsilon*c*Z)/2`. In the file g0 has epsilon +1 and g1 has epsilon −1.

The included vector and spin bridges are columns, each listing native coordinates
with signed coefficient triples. The native spin intertwiner has exact rank 32;
all 320 split Clifford actions are checked against the pinned table. The
abstract spinor |0〉+2|5〉 is calibrated to λ15/2, so the input is exactly
−(a2∧a6)λ15/2 and its detector is a2 λ31. Each of the 560 nonempty native pair
tensors is separately tested for gamma-trace zero, p-transversality, and its
stated chirality. This is not the compact cochain transport.

    CARGO_TARGET_DIR="$scratch/target" cargo run --release --locked --offline --manifest-path "$here/Cargo.toml" --bin native_export -- "$here/frame.json" results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin > "$scratch/native.json"
    cmp "$here/vstar-native-eight.json" "$scratch/native.json"
