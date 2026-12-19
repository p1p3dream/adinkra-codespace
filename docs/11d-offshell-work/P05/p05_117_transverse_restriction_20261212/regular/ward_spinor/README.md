# The actual 117: full-stabilizer regular Ward residue

**On the pinned normal trait the [possible pole](../ward_residue/FULL.md) is absent.** The reflection-even t⁸ form gives an integral reciprocal comparison for all 32 charges and the generic connected little group, with nonzero physical first normal. This is a scoped positive answer to the [marked comparison test](../../../p05_117_gauge_complex_diagnostic_20261210/original/after-ordered-product/NEXT.md), after the indicated constant phase extension. It is **not** a kinetic solution with just the original wave.

## Actual source

Use the [signed frame](../ambient/AUDIT.md), t²=δ, and the actual equation mark v at δ=1. After active reduction the block is Y ⊗ M₊, with Y=44+84 and M₊=128+432 the positive reflection half. Raw counts are odd. The joint kernel Z of count one and count three is Spin(9)-stable. By the [character argument](../ward_residue/FULL.md) it suffices to detect the positive determinant half-character of the GL4 cover, dimension 38. The old invariant rank-49 gate does not test this block.

For nine transverse axes use the corrected mixed operator M_a. It flips reflection and leaves the charge chirality X=128 of v unchanged. Apply an odd Clifford matrix unit from an even creator mask x to an odd mask y. Thus use the equivariant map

    V₉ ⊗ Hom(X,Y) → Y ⊗ M₊,     e_a ⊗ E_yx ↦ E_yx M_a v.

Equivariance uses the compact invariance of v. No surjectivity assumption is needed. In the creator order (0,1,2,4,8,3,5,6) and plane axes e_odd ± e_even, [source.rs](source.rs) imposes doubled weight (1,1,1,1) and kills six simple sl4 raising and lowering generators using vector action plus commutator. All 65 lifted integer tensors satisfy the exact root conditions, coefficients bounded by four. They need not be independent after mapping. The right spectator sign of an odd left word is positive on the even right masks used for the decision.

Read the 216712 terms of the authenticated degree-four equation. The [archived mixed operation](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/mixed/upstream/README.md) is first order, not the Hessian. The coordinate derivative uses the compact tangent and Euler coefficients 4−r and r; add the native right lift. Keep the common scale two. An output lambda degree r uses input r+1−2i in the two tangent terms. Both oscillator transforms use the spectator twist.

## Certificate and consequence

The preliminary [screen](screen.log) is separate. A disjoint panel at r=0, right masks 252,250,249,246,245, uses exterior words m with 16−popcount(m) equal to one or three. The [nonzero rows](rows.log) reach ranks 12,12,25,34,38 modulo 65521 in 298652 forward updates. The [independent audit](audit.log) verifies a 38-square minor with determinants 57821 modulo 65521 and 8788 modulo 65537. All input denominators are units. One such minor proves the characteristic-zero lower bound. The exact upper bound is 38, so Z contains no positive determinant half-character. Every spinorial constituent would contain one, hence Z=0. No sampled zero is treated as a global identity.

On positive Y the exponent −5 is impossible. Odd parity raises both floors to −3. All entries on S × F and F × S in the [floor argument](../ward_residue/README.md) are now regular for the same t⁸ scale. The marked contraction is 128 up to a nonzero phase and normalization, with exponents 8−5−3=0. This does not remeasure ordinary +2 or raw −4.

On F × F the odd-count blocks X ⊗ M₋ and Y ⊗ M₊ have floors at least −3. There are no cross couplings by chirality and reflection. Both vanish modulo δ since 8−3−3=2 in t. Thus the specific even Hessian has **at least 2·128·560·256 = 36,700,160 null directions**. This is not a bound for arbitrary anti-invariant admixtures. The original equation still has 256 nonzero-null states. Ordinary origin cohomology 583 and matched defect 329273 are distinct. No global action or strict off-shell irreducibility follows.
