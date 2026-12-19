# Special-fibre third-lift obstruction for the null-leg scalar

> **Superseded proof, 14 November 2026:** This note used three erroneous degree-two homogeneous vectors. The [corrected replay](direct-splitting-coupled-vector-320-degree2-kernel-correction-20261114.md#repaired-null-leg-third-lift-gate) uses the actual kernel basis and still excludes the null-leg leader, with a simpler one-support separator. The old rank and separator below are historical and must not be cited as the proof.


## Scope

This result concerns the scalar sector of the fixed coupled four-form-plus-vector (320) constraint at the generic null **special fibre**, after the exact FK active-Morita and Spin(9) frame joins. It is not a regular-DVR calculation and does not address every possible parent construction.

The degree-zero scalar source line on abstract null leg 10 is killed by the special-fibre diagonal map. The degree-one active-factor map is injective. Consequently, a first correction to this leading line, if it exists, is unique. The degree-two diagonal scalar kernel has dimension three: one Spin(9) 36 line and two 84 lines. Those are all homogeneous degree-two scalar adjustments available before the third-lift equation.

## Exact continuation through degree two

The [full first-lift receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_n0_full_first_lift_v1.json), SHA `fa89737724079ae423d3ea9f6535216bc92b5ba385000720987ed8aa6d6d6162`, verifies the degree-one equation on all 720,896 target cells. In the saved common numerator normalization, its correction is `-i/2304` times the invariant degree-one scalar combination `source1[0] + source1[3] - 21*source1[4]`.

The [degree-two scalar-basis receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_n0_degree2_scalar_correction_basis_v1.json), SHA `c83bc157cf91a6590e07cb06cc21805ad91e17296ac6e0a4880b5f393e75810a`, constructs two invariant source vectors of 3,904 and 8,288 terms. It checks the full Spin(9) weights, raising equations, and lowering-path relations. The [full second-lift receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_n0_full_second_lift_v1.json), SHA `41f6ee8b1b6e730729ce9c6aea35a181bca3a109789078a3f9d55a1a14ae03c7`, verifies zero residual on all 5,406,720 degree-two target cells. One normalized correction uses the two saved degree-two vectors with respective abstract coefficients `1/98304` and `1/1769472`.

## Third-lift separator

The [homogeneous-kernel basis](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json), SHA `4c625a3e2338a71a475dbf6882fcd668f765b40418230ea5da4b690cee8d2623`, constructs all three degree-two scalar kernel directions. Their supports are 4,704, 8,080, and 4,128 terms. The 36 vector is exactly equal as a primitive coefficient list to the independently constructed earlier 4,704-term scalar candidate.

The radical degree-raising residual of the displayed degree-two correction projects to the complete degree-three target highest types 128 and 432. In their saved target bases, the baseline coordinates are

- 128: `(0,0,0,0,0,0,9504,22176,0,0,0,0,0,0)`;
- 432: `(0,0,0,0,0,0,-12672,0,0,0)`.

The [affine obstruction receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json), SHA `21cf6f722dd68000cafc125d7d7f5328acc9bfdb1c2dcb1ae54f700eedf497aa`, checks exact full-tensor reconstruction of the baseline and all three homogeneous-shift projections. Coordinates 6 and 7 of the 128 target and coordinate 6 of the 432 target vanish on every degree-three active-factor source column and on every homogeneous degree-two shift. They read `9504`, `22176`, and `-12672` on the baseline residual. Any one of these rows is a complete separator. The combined 24-by-22 exact matrix has rank 18; appending the residual increases it to 19.

Therefore the pinned null-leg-10 degree-zero scalar has **no third correction in this fixed special-fibre coupled scalar complex**, even after arbitrary homogeneous degree-two scalar adjustments. The obstruction occurs after two exact corrections, not at the first or second lift.

## Boundary

This excludes one specified leading scalar line. It is not a theorem excluding every degree-two or higher leading scalar, every solution of the full 496-by-393 integral scalar block, every parent construction, or the desired off-shell physical representation. The complete integral image lattice, Smith valuations, incoming odd-16 sector, physical readout, and off-shell closure remain open.

## Remaining degree-two leaders

The same projections classify the complete three-dimensional degree-two diagonal scalar kernel as potential *leading* terms. The [first-lift classification](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fk_degree2_leading_first_lift_class_v1.json), SHA `b195f9e80782e7f22349cc3af47582cd6689d5c3f51774208bd1aca5a0872c5b`, gives exact augmented ranks `18,17,17` against the degree-three active-factor image of rank 17. The 128-channel annihilator pairs `-10560,0,0` with the 36, first 84, and second 84 directions. Hence any leading combination with a nonzero 36 component fails this first-lift factor gate. The two pure-84 directions pass it, but their complete invariant degree-three corrections and later lifts have not yet been constructed.
