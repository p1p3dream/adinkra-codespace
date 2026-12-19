# An eight-sector quotient of the full 117: a smaller generic completion with a singular rotation limit

**Decision.** There is a matched quotient of the actual pinned single117 pair of rank **2,097,152 per term** carrying the same **256 nonzero-null waves**. It preserves the 32 charges and the indicated transverse Spin(8) regularly. Over the original characteristic-zero generic field K it admits a new connected little Lie algebra action making it jointly irreducible with the charges. That new action does **not** extend regularly even on transverse Spin(9). It changes the geometric multiplicity from the 117 pair to a 45 pair in the 4C₂ convention. It is not a quotient under the original full little group, nor is it absolutely simple.

In contrast, **no** nonzero matched quotient of the smaller transverse span V, including V itself, admits such a generic completion with a regular compatible Spin(8), even allowing a replacement Spin(8) action. The distinction is the number of copies of each eight.

## 1. Which generic rotations could work?

Use the [single117 carrier U](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) over the pinned fraction field K, normal parameter δ. Write S for the [split generic charge simple](../../garden/README.md) of dimension 65,536. Rotation types below are on **multiplicities**, after subtracting the canonical spin implementer on S, not on the component fields. For the infinitesimal label action L the implementer in the Clifford algebra is the bivector realizing [J(L),q(v)] = q(Lv); in an anticommutator-dual basis use half the sum of q(L e_i) q(e^i). Its commutator action and the bivector bracket give a Lie lift over K. Any other implementation differs by a representation on the multiplicity space. This separates the inherited and reassigned actions.

Here D5 denotes the generic little algebra after splitting, B4 the transverse algebra, D4 the stabilizer of the chosen ninth transverse axis in B4. The two D5 multiplicities of U have doubled weights (3,3,1,1,±1). The extension K(√(-δ)) exchanges the two signs. Interlacing to B4 forgets the sign, so the D4 restrictions agree. The following table counts copies **per D4 chirality for one sign**. Call the D4 types of doubled weights (1,1,1,±1), (3,1,1,±1), (3,3,1,±1) the 8, 56, 160 respectively.

| D5 weight, doubled | dimension | 8 | 56 | 160 |
| --- | ---: | ---: | ---: | ---: |
| (1,1,1,1,±1) | 16 | 1 | 0 | 0 |
| (3,1,1,1,±1) | 144 | 2 | 1 | 0 |
| (3,3,1,1,±1) | 560 | 1 | 2 | 1 |

For a charge subquotient with inherited D4 of U the available dimensions in copies per chirality are (2,4,2). The table is exhaustive for potential D5 extensions: integral orthogonal weights cannot give the half-integral D4 types. For half-integral weights the largest attainable first and third coordinates under the two interlacings are the D5 first and third coordinates themselves. Hence in doubled notation they are bounded by 3 and 1. Dominance gives precisely the listed cases. Descent over K requires both signs with equal multiplicities, since the nonsplit final plane interchanges the spin nodes. A pair of 144s already exceeds the eight budget. The only nonzero possibilities are the original pair of 560s or **one pair of 16s**. Imposing the original geometric Casimir thus forbids any size reduction with this inherited D4.

On V the D4 multiplicities are instead (1,1,0). Even a fresh regular compatible D4 on a matched quotient of V has multiplicity-free generic types by the [leading-plane theorem](../rigidity/README.md). Every possible D5 extension here would give even multiplicities by descent. This proves the claimed obstruction on V without fixing the D5 mixed rotations. It matters that the extension must be defined over K.

## 2. The actual quotient of U

Take N to be the full sum of the 8 types in the geometric multiplicity of U restricted to D4, and Y to be the sum of the 56 and 160 types. Both are defined over K by isotypic projection (the D4 quadratic Casimir distinguishes the three sizes). N has dimension 2(8+8) = 32. Use the equation-side generic kernel S ⊗ Y and its field preimage under the actual generic differential. Intersect each with its own integral lattice in U, then quotient by those saturated intersections, **not** by applying denominators to special-fibre components. Both terms are free. The equation and inherited signed charge conventions descend. These projections are even: parity relative to S commutes with the connected multiplicity action, and on U is scalar by joint simplicity over K. The D4 action remains regular by stability of the intersections.

### Does the removed pair take the wave?

No. Here the generic branching calculation alone is insufficient. Let W be the parent equation cokernel. The removed cokernel injects into W by uniqueness of the generic preimage. If its image is nonzero, pass to the regular active corner, then take corrected D4 invariants of the integral lift. The read in that corner is a single trivial line, so it remains nonzero. This uses exactness in characteristic zero, or compatible invariant projection on the jets. In the [count frame](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md) δ = t², undo T_t and take odd count. The coefficient at exponent -5 must have nonzero count-five read and **zero entire count-three projection**. The removed isotypes are constant in this frame: the transverse rotations and the radical spin lift on the simple factor preserve count transport. Count reflection exchanges the two generic sheets and preserves these isotypes. Thus the odd part of their sum is identified by projection with one sheet.

On a single sheet, after active removal the radical simple restricts to 44 + 84 + X with X = 128. Only X has half-integral weights. Under D4 it contains each 8 and 56 once, no 160. The removed multiplicity on the sheet contains two of each 56 and one of each 160. Hence there are exactly **four** possible odd invariant directions in the removed space. This counts all candidates for the exponent -5, not merely a trial family.

Let v be the actual normalized equation seed at reference norm and w the archived geometric mixed square on v between the ninth axis and the normal. Both are D4-fixed after active correction, and odd under count reflection. For w use the [center-free square](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/README.md): the full left lift has been subtracted, and both fixed axes commute with D4. The square has two count-reflection-odd generator factors. Write P and Q for the two 56 projectors on X. The four columns

    512 P v,   512 Q v,   512 P w,   512 Q w

lie in the removed space: in a D4-invariant tensor the projected first factor can pair only with its dual type on the multiplicity side. They are constructed by even Clifford matrices. They do not need an invariant extension of an arbitrary projection to raw coordinates.

The archived raw addresses (r,u,m) = (0,31,m), m in the indicated order, give this **count-three** matrix modulo 65521:

| m | Pv | Qv | Pw | Qw |
| ---: | ---: | ---: | ---: | ---: |
| 65311 | 62057 | 3155 | 35591 | 49760 |
| 65390 | 28239 | 48854 | 27628 | 13265 |
| 65438 | 7801 | 48517 | 16966 | 43113 |
| 65453 | 53257 | 49204 | 36595 | 35903 |

All columns include the displayed scale 512. The determinants are **50828 mod 65521** and **21407 mod 65537**. See [independent checks](AUDIT.md). Thus these four directions span and the count-three map on the entire removed invariant space is injective in characteristic zero. This is a new restriction of the archived rows, not the old rank-50 ordered-product criterion. No vanishing at a single point is promoted to global vanishing.

The necessary exponent -5 therefore cannot occur. The removed differential is invertible, having zero cokernel and being generically invertible. The resulting quotient has **2,096,896 units and 256 simple δ factors**. The projection identifies its special field kernel and equation cokernel with those of U and preserves the ordinary first normal by naturality. The 256 are not 32 independent waves.

## 3. Generic completion and its exact limit

For existence over K, the generic ten-vector has four hyperbolic pairs from the split transverse eight and the residual plane of discriminant class -δ in the signed convention. In the even Clifford algebra take the simultaneous vacuum idempotent for the four pairs. Its corner is the even Clifford algebra of the plane, L = K(√(-δ)): only plane-even monomials survive between vacua. The left ideal generated by the idempotent has K-dimension 32 (sixteen occupations with a two-dimensional plane factor of the matching parity). After splitting L the two vacuum lines generate the two inequivalent half-spin modules of dimension 16. Bivectors act over K. On the split D4 this gives two copies each of the two half-spin eights, hence a K-isomorphism to N. Transport this action through any such isomorphism, add the charge implementer, and use the generic differential to identify the field and equation rotation actions. The resulting generic action agrees with the inherited D4. This is an existence construction, not an integral change of basis on U.

Over the splitting field each half-spin multiplicity occurs once and yields one joint simple with S. The two are exchanged by descent; a proper nonzero generic joint submodule over K is impossible. The geometric half-spin weight gives 4C₂ = 45, **not 117**. Charges alone remain reducible, with 32 copies. No new generic little-group action is being attributed to the parent quotient map.

Regularity fails already at B4. A regular transverse implementation would leave a trivial quotient after active removal on W. The invariant projection would then force a singlet generically, as in the [regular rotation test](../quotient/README.md). The radical simple is 44 + 84 + 128, so no multiplicity representation of dimension 32 can supply such a dual type. This also forbids an alternative regular B4 on the same matched quotient. Thus a **generic** completion with eight-axis covariance is possible, but the ninth transverse direction cannot be added regularly.

This result is on the pinned family only. Ordinary +2 and raw -4 are unchanged. The 583 ordinary origin dimension and 329273 matched-image defect are distinct from the 256 nonzero-null wave states. No polynomial 11D presentation, strict off-shell closure or global action follows.
