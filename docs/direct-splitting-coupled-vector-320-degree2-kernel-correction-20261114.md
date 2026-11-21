# Correction: archived degree-two leaders are not kernel vectors

**14 November 2026.** The previously reported finite scalar null section supported in radical degrees two through four is **withdrawn**. Its three purported degree-two homogeneous kernel leaders have nonzero diagonal coupled-constraint images. The error is visible before any first-lift, zero-tail, DVR, or physical-readout question arises.

The [exact correction receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_degree2_old_kernel_correction_v1.json), SHA `71b4ef6bc37f9d06881c71e844b64e9857ef6768e614a38d23f6b526e24b8d3a`, contracts each archived invariant scalar against its complete radical highest covector. The result is a nonzero scalar multiple of the archived external-physical highest seed, so applying the independently checked physical active-factor matrix gives the full invariant target's highest coordinates. All three images are nonzero:

| Archived leader | Signed highest projection scale | Nonzero active highest coordinates |
| --- | ---: | --- |
| degree-two 36 | -4 | rows 1, 3, 6: `179200i, 143360i, -143360i` |
| degree-two 84a | -2 | row 7: `3717120i` |
| degree-two 84b | -4 | row 7: `-1115136i` |

Consequently, the advertised leading combination `4*K84a - 21*K84b` has row-seven image **`38286336i`**, not zero. The archived coefficient vectors `(0,0,0,2,-5)`, `(0,0,5,0,0,33,0,0)`, and `(0,0,1,0,0,0,33,0)` are not in the physical active-factor kernels. The independently certified actual factor-kernel bases are `(0,0,0,1,-20)` for the 36 and `(0,0,10,0,0,33,0,0)`, `(0,0,1,0,0,0,132,0)` for the 84. The archived leader construction verified Spin(9) invariance but did **not** verify the diagonal coupled equation for its chosen coefficients. A subsequent summary set `degree2_diagonal_constraint_zero` to true without recomputing it.

The [normalized first-64-column assembly](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_normalized_scalar_first64_v1.json), SHA `9edf00b8f68134802fc7207b966452a1fe107ec202185d3c7ff942c979900ddb`, independently reconstructs the same `38286336i` row from the completed scalar bands. Its source scalars are divided by the [exact highest-contraction scales](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_scalar_row_normalization_k0_k5_v1.json), SHA `f3d744052d9850c0f64646ba09f32408fe32c40dc59474b111331040b0a25892`, so the active diagonal and off-diagonal blocks share a target coordinate convention. The 496 by 64 polynomial block has **746** nonzero entries and a nonzero 64 by 64 minor at `s=0` at two primes, as well as full column rank at `s=1,2`. A nonzero modular minor proves characteristic-zero full column rank. Thus no scalar source supported **only** in radical degrees zero through four lies in the coupled kernel at the null special fibre. Higher-degree source columns can still cancel low-degree output rows, so this is not a full 393-column kernel theorem.

## Corrected leading-degree test

The actual factor-kernel vectors have now been retested with the normalized complete low-degree bands. The [corrected lift-gate certificate](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_corrected_degree2_leading_gate_v1.json), SHA `04f45a4ca267ddc70210702f7abf533f0affbf40eb7ebcfc21348f859ddaf7cf`, uses exactly the one 36 and two 84 vectors from the saved rank audit, not the erroneous archived leaders. At radical degree three the active image has rank **17**. The 36 residual raises it to **18** and is separated by a three-support exact covector with pairing **-93,984**. Each actual 84 residual lies in the active image.

Allowing both degree-three homogeneous kernel shifts and every degree-four source column, the degree-four correction image has exact rank **22**. Each 84 residual raises it to **23**; the two jointly raise it to **24**. Two exact two-support separators have pairing determinant **85,524,373/12,544**, so **no nonzero combination** of the actual 84 directions completes the second special-fibre lift. Thus no invariant scalar solution can have lowest nonzero radical degree exactly two in this coupled map. This does not address other lowest degrees, derivative-mixed constructions, or the physical off-shell problem.

## Repaired null-leg third-lift gate

The degree-zero null-leg branch has also been rerun with the actual degree-two homogeneous kernel basis. The [corrected third-lift receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_corrected_null_leg_third_gate_v1.json), SHA `ddd2a49e122c55f2bc171155d932a92d4cc9ff9cd9e1c80c08c66dd382cb9a00`, retains the unique degree-zero leader and exact first and second corrections in the common normalized matrix. The degree-three active image plus all three **actual** degree-two homogeneous shifts has rank **18**; the residual raises it to **19**. A one-support separator on target row six kills every correction column and pairs **11/3072** with the residual. Thus the null-leg leading line still fails its third special-fibre lift, now for a valid and simpler reason. The old proof's homogeneous basis was wrong; this receipt supersedes it.

## Dependency reclassification

- The archived `fk_n0_degree2_scalar_kernel_basis_v1` vectors remain invariant scalars, but **not** kernel vectors.
- The archived first- and second-lift, affine-survivor, finite-zero-tail, and first-order DVR calculations retain their scoped tensor arithmetic. They do **not** establish a finite null section or an obstruction to lifting one. Their former section-level interpretations are withdrawn.
- The old degree-two leading-kernel classification is invalid for the same reason and must be redone with the actual factor-kernel basis.
- The old null-leg third-lift proof used erroneous homogeneous vectors and is superseded by the corrected replay above. The negative conclusion survives with a one-support separator, but not by the old proof.
- The complete physical factor maps, invariant scalar basis constructions, separately checked off-diagonal bands, radical Hodge identities, and nonnull scalar-image support are not overturned by this correction.

The next decisive task remains the full normalized 496 by 393 scalar constraint with its `Fhat` row and regular-DVR valuation, followed by the incoming odd-16 block and null rotations. No irreducibility or off-shell conclusion follows from this correction.
