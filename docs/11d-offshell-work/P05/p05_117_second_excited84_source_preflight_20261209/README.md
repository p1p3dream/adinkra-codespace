# Second excited transverse 84: 15400 source preflight

This is source and comparison preparation only. It does not measure a new physical row, rerun any older tower, or determine occurrence.

## Character and deck complement

The B5 highest weight is (3,1,1,1,0), dimension 15400. The D5 interlacing branches, all multiplicity one, are:
 
| Weight | Dimension |
|---|---:|
| (1,1,1,0,0) | 120 |
| (1,1,1,1,0) | 210 |
| (2,1,1,0,0) | 945 |
| (2,1,1,1,0) | 1728 |
| (3,1,1,0,0) | 4312 |
| (3,1,1,1,0) | 8085 |

The exact integer D5 Weyl alternant with the exterior creator character gives 4,16,26,29 maps at j=1,3,5,7 for the fixed odd abstract creator chart and both calibrated geometric 560 halves. Degree 8 is absent. The raw deck exchanges geometry halves and grades j and 16−j; all source D5 branches have fifth weight zero. The local half-trace uses 75 low representatives, not 150 independent directions. The per-branch and per-sheet reciprocal counts are in roster.log. These are generic characteristic-zero Hom counts, not pole ranks.

## Unit mark and scalar order

Use the same signed Witt conventions as the first-excited 84, k=w₁, ℓ=w₆/2, k·ℓ=+1 and u=w₂∧w₃∧w₄. In V⊗3003 take v*=ℓ⊗(ℓ⊗(ℓ∧u)), with original 3003 tensor in the inner parentheses. Its boost is −3. It belongs to the Cartan 15400 component: the whole boost −3 space in V⊗3003 is the unique 84, and the 15400 character already exhausts that space. Contract both explicit vector slots with k and the form with i_k, then pass to the transverse quotient. The result is +u, with no factorial or extra minus sign. The additional ℓ contraction against the matched p_δ is 1 exactly. This is the signed abstract mark, not an independently constructed marked D5 atlas or raw count-five covector.

In the same selected trait and momentum-multiplication convention as the first excitation, the extra factor contributes one power of t (δ=t²), shifting the generic reference from t⁻³ to t⁻². It does not assert that every intertwiner factors through the first excitation. At boost μ, in its matching parity, the J-even power at invariant order n is d+μ−2+2n. The input deck eigenvalue is (−1)^(μ−2), and the raw deck is (−1)^d. At the mark, the positive half-trace has unit multiplier on odd raw counts and zero on even ones: (1−(−1)^d)/2. Count five on the mark would be ordinary at n=0 only, assuming the inherited divided-normal count-five comparison and verified momentum normalization.

## Necessary grid at constant order

The compact roster is computed by cancelling only the nine noncompact B5 denominator factors in the B5/B4 Weyl character formula and taking transverse dominant coefficients. The total dimension and boost symmetry are checked independently of the D5 exterior computation. Repetitions below mean distinct compact copies.

| Boost μ | Compact types | Negative raw counts d |
|---:|---|---|
| −3 | 84 | 1,3 |
| −2 | 36+126+594 | 0,2 |
| −1 | 2·84+231+924+2457 | 1 |
| 0 | 36+126+2·594+910+3900 | 0 |
| +1 | 2·84+231+924+2457 | none |
| +2 | 36+126+594 | none |
| +3 | 84 | none |

First test the actual −3 mark at d=1 and d=3, powers −4 and −2. Full masks at r=1,3 use the same compact weight/parity gate as the first excited 84 (the added ℓ is transverse scalar), but only with newly lowered 15400 columns. If needed, disjoint partial masks at the same mark require the calibrated vacuum factor and their own signed weight gate. If these are deficient, the next boost family is μ=−2, even d=0,2; neither bring forward physical values from older inputs nor infer membership from a deficient necessary block.

## Physical gate, not yet passed

1. Construct all 75 highest lifts in the actual odd creator frame by unit minors against the branchwise roster, retaining each original trace/raise equation and exact local-lift provenance.
2. Construct the marked D5 projections and chronological words for all six branches in the signed Cartan source frame, including relative scales and an exact reconstruction of v*. Do not presume that character occurrence proves a nonzero marked component.
3. Bind native geometric chirality, actual one-creator signed conversion and geometry-to-vacuum transport to existing anchors, with a fresh inverse check on every new marked mask/rail. Preserve the good-prime denominator proof.
4. Bind the inherited actual count-five ordinary normalization and the new extra momentum factor to the literal marked comparison. Then a full-width necessary negative-pole minor with independent evaluation suffices for exclusion. A positive verdict instead needs full regularity and a nonzero ordinary read in the actual matched presentation.

## Replay

Build and run count.rs and compact.rs independently with `rustc --edition=2021 -O -C overflow-checks=yes`. The logs contain only character data. No selected seed, terminal read or GPU is used.
