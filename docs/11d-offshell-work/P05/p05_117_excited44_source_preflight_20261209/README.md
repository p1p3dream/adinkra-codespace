# First excited 44 tower (7150): source-only preflight

The archive search found threshold/dimension references and the unit bottom-1144 TT comparison, but no equivalent first-excited-44 branch roster, source atlas or pole grid. This note does not evaluate a coefficient or assert membership.

## Exact signed generic roster

The B5 source is the Cartan product of the vector with the Weyl 1144, with highest weight (3,2,0,0,0), dimension 7150. B5-to-D5 interlacing gives μ₁=2 or 3, μ₂=0,1,2, and the remaining μᵢ=0. The six distinct branches and the low-degree selected Hom multiplicities are:

| D5 weight | Dimension | Marked Fock1/geom0 j=1,3,5,7 | Fock1/geom1 j=1,3,5,7 |
|---|---:|---|---|
| (2,0,0,0,0) | 54 | 0,0,1,0 | 0,1,0,1 |
| (2,1,0,0,0) | 320 | 0,2,0,3 | 1,0,3,0 |
| (2,2,0,0,0) | 770 | 1,0,2,0 | 0,2,0,3 |
| (3,0,0,0,0) | 210 | 0,1,0,2 | 0,0,1,0 |
| (3,1,0,0,0) | 1386 | 0,0,3,0 | 0,1,0,4 |
| (3,2,0,0,0) | 4410 | 0,1,0,3 | 1,0,3,0 |
| Both geometry halves | | 1,4,6,8 | 1,4,7,8 |

count.rs uses the exact signed Weyl alternant on exterior creator characters with the two selected geometric 560s. All even j vanish: an even exterior degree has integral weight lattice, the vacuum geometry is half-integral, and these inputs are integral. Thus the combined multiplicities at j=1,3,5,7,9,11,13,15 are 2,8,13,16,16,13,8,2, total 78 at either fixed creator polarization. The sheet switches j with 16−j and exchanges the geometry signs. There is no self-paired degree eight. The two deck eigenspaces each have dimension 39; the negative one uses the additional sheet factor in rational descent. These are generic Hom dimensions, not a physical pole rank.

## Marked ordinary source and normalization

Use the exact bottom Weyl frame with k=w₁, ℓ=w₆/2, x=w₂ and k·ℓ=1. The new source is

    T*=ℓ⊗(ℓ∧x)⊗(ℓ∧x).

It lies in the Cartan 7150: the lowest boost grade −3 of V⊗1144 is exactly ℓ tensored with the old lowest 44, and this is the unique extreme 44 of the Cartan component. The marked full-source detector contracts the added vector leg and each Weyl pair with k, then passes to the screen. It gives +x², with no new factor or sign. The fixed-vector null-rotation coinvariant is the extreme 44 by the same PBW argument as for the bottom Weyl source. As an additional source-only control, probe.rs splits T* by the six distinct exact D5 quadratic Casimir eigenvalues in the marked split frame; each projection is nonzero and the six reconstruct T*. The checker uses no native physical row and does not provide the lowering-word atlas.

At the actual matched trait p=k−2δℓ, the added linear momentum factor p·ℓ is identically 1. The existing normalized ordinary TT comparison therefore stays unchanged. In its 231 independent bosonic coordinates the archived first-normal z=(e21+2i e22−e30)/4 pairs to +1 with ρ=e^21−i e^22−e^30. The off-diagonal coefficient 2 is required and not a new normalization for the first excited source. Use the existing actual matched quotient comparison with its boundary annihilation, not ρ as a raw ambient row. The pinned bottom ordinary TT arithmetic receipt is a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d.

## Constant J-positive necessary pole grid

On the smooth normal square-root cover δ=t², write p_δ=t B_t p₁ with B_t k=t⁻¹k. The old bottom-Weyl prefactor is t⁻³; attaching one momentum leg contributes t, so the matching first-excited convention is t⁻². Thus a raw row of radical count d on input boost μ has exponent d+μ−2 at constant invariant order. The positive deck sector requires that exponent even; the negative deck sector has the opposite raw parity and its separate extra t. The absolute-boost decomposition below is computed independently from the exact B5 virtual character h₃h₂−h₄h₁−h₂h₁+h₁ with the signed B4 alternant. It retains all multiplicities.

| μ | Compact types | Forbidden raw d at constant J-positive order |
|---:|---|---|
| −3 | 44 | 1,3 |
| −2 | 9 + 231 + 156 | 0,2 |
| −1 | 1 + 36 + 2·44 + 495 + 910 | 1 |
| 0 | 2·9 + 2·231 + 156 + 2574 | 0 |
| +1 | 1 + 36 + 2·44 + 495 + 910 | none |
| +2 | 9 + 231 + 156 | none |
| +3 | 44 | none |

At T*, μ=−3, the necessary d=1,3 rows occur at powers −4,−2. Count d=5 has power zero in the constant positive sector and is the only ordinary matched count relevant to this comparator under the established count-five premise. Independent invariant orders and the other deck parity cannot cancel these negative coefficients on the same raw input/count. The table is a block prescription, not a list of scalar rows already measured.

Missing for an exclusion: a complete exact integral source frame and signed marked native transports for the selected 39 directions, the actual raw deck/boundary compatibility on this source as needed by those transports, and a separating necessary physical panel (or a proof the ordinary comparator kills its kernel). Missing for admission: full regularity and a nonzero correctly normalized ordinary matched value of a regular candidate. The bottom comparator itself is already pinned, but an actual selected-source response is not established here.

Compile count.rs, compact.rs and probe.rs independently with rustc --edition=2021 -O -C overflow-checks=yes. Their stdout is archived in roster.log, compact.log and probe.log. No device, seed or previous result array is read.
