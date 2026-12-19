# Twice momentum-raised spinor: 45760 marked source and normalization

This is source-only work. It uses the established signed D5 frame and does not compute the generic multiplicity roster, highest source systems, or any physical row.

## Unit mark and comparison

Let T* = −(w₂∧w₆)λ₁₅/4 be the unit bottom spinor input, with k=w₁, ℓ=w₆/2 and k·ℓ=1. Take v*=ℓ⊗ℓ⊗T* in the Cartan component of Sym²(V)⊗1408, of B5 highest weight (7/2,3/2,1/2,1/2,1/2). Its boost is −7/2. The lowest boost grade in the tensor product is unique and equals ℓ⊗ℓ times the bottom transverse 128. Thus it belongs to the desired Cartan component. The raw normalized tensor has sole canonical coefficient −1/2 at [6,6,2,6,15].

Contract the two added vector slots with k and apply the earlier fixed-null spinor detector to the bivector-spinor. The result is the same unit x⊗λ31. On the actual matched trait p=k−2δℓ the additional multiplier (p·ℓ)²=1 identically, including its first normal derivative. Thus the previously normalized ordinary 352-slot comparator is unchanged: it is the boundary-annihilating rho on the marked first-normal z in the actual quotient, with rho(z)=1. This uses the accepted matched comparison and literal prior spinor sign; the source detector alone is not a substitute for the quotient map or a physical coefficient.

With δ=t², the two extra momentum factors raise the bottom reference prefactor t^(−7/2) to t^(−3/2). At fixed boost μ the actual raw exponent is d+μ−3/2 at constant invariant order. The raw sheet sign is S=(-1)^d and the input sign is A=(-1)^(μ−3/2). In the convention where the inverse spin lift has eigenvalue exp(iπμ), its compensating scalar is +i, not the −i used for 10240. At this v* the sign A is −1, so the J-positive half-trace keeps the odd raw coordinates unchanged, not halved. Its proposed necessary rows are d=1,3 at exponents −4,−2; count five is the ordinary constant and no other raw count contributes under the accepted comparison. The next lower-boost-band necessary counts would be μ=−5/2 at d=0,2, μ=−3/2 at d=1, and μ=−1/2 at d=0; this document does not furnish those additional marked inputs or claim sufficiency from the extreme rows.

## Signed exact lowering atlas

The split chart is X1…X5,Y1…Y5,p. Tuple slots are [vector1,vector2,ascending bivector pair, abstract spin mask]. The familiar signed vector/spin bridge is pinned by hash, and the two vector slots are preserved symmetrically without inserting an extra factorial. Six distinct exact D5 quadratic Casimir eigenvalues separate the tensor components. In each, the signed source central involution is fixed by screen inversion on the four vector slots times the Γ(p)/(2c) eigensign. The verifier independently checks this combined sign and gamma trace on the actual transposed raw SQPGATE1 coefficients.

| Branch | Lowering words per signed branch | Center epsilon vs. fifth doubled weight |
|---|---:|---|
| 144 | 1 | opposite |
| 560 | 4 | same |
| 720 | 5 | same |
| 3696 | 23 | opposite |
| 2640 | 9 | opposite |
| 15120 | 65 | same |

All twelve projected vectors are nonzero. Each corresponding literal highest is normalized to first nonzero coefficient +1 and its lowering expansion reconstructs that exact projection. The recorded sum recovers the original unit ambient input. The key for a highest solver is (kind,source_last_weight). Do not use the source center as the target geometric center. Input words are zero-based chronological simple roots in the established native split convention, with exact coefficient triples [real numerator,c numerator,denominator] in Q(c), c²=−1; pivots and coefficient denominators are units at 65521, c→41224.

For replay run the release Rust executable with the pinned vstar-native-eight.json signed bridge and the immutable SQPGATE1 device file. Compare output with marked-vstar.json. These are source prerequisites only. No assertion of a regular lift, a physical coefficient or a vertex threshold follows from them.
