# No free saturated kernel in any of the 510 whole-level cuts

**Both sides fail at the origin.** In the notation of the [compensator test](README.md), let X be any proper nonempty union of complementary right Fock levels of the 11D scalar U, Y its complement. Define

    K_X = U ∩ U_generic[X] = ker R_Y,
    0 → K_X → U → F_Y → 0,    F_Y = im R_Y.

The intersection is in the generic scalar and includes no chosen unsaturated factors. Work over the eleven momentum polynomials in characteristic zero after complexification. Both K_X and F_Y are locally free away from zero; neither is free at zero. In particular the actual saturated gauge image cannot be resolved by a single injective list of free component parameters. The component projective dimension of F_Y at zero is at least two by the short exact sequence. This is not an exclusion of deeper gauge towers.

## Null grading test

By [one-sided positivity](independent.log), only masks 480,482,488 could have free K_X. All contain degree 8. The following argument applies to **every** proper X containing degree 8.

Give PBW letters degree one, momentum degree two, and the PBW unit degree zero. The operator R_Y is homogeneous since h has degree two and δ has degree four. Hence K_X is a graded module. If it were free at zero, homogeneous equivariant lifts of its minimal generators there would make it graded free globally: the graded cokernel vanishes by graded Nakayama, and the kernel of the resulting free cover has rank zero and sits in a free module. This uses the global homogeneous kernel, not freeness of an arbitrary nonhomogeneous presentation on a punctured set.

The Spin(11) generator character restricted to Spin(10) must then equal the generic character of K_X. The generic simple has greatest doubled first weight 8; the right exterior degree eight supplies another 8 by filling all eight positive weights. Thus there is a Spin(11) irreducible generator with both first weights ±16 and some common degree e.

Combine the grading with the first-weight torus. In one orientation the 16 active letters have combined weight 0 and the 16 radical letters weight 2. The momentum component in their active square has combined weight 0; choose the nonzero null point there. This torus fixes that point, so the fibre of a graded free generator of degree e would contribute both e−16 and e+16. The fibre of U has weights 0,2,…,32. Since F_Y is free at that point, specialization of the short exact sequence stays exact. Therefore e=16 would be forced and weight zero must occur in K_X there.

But the entire weight-zero space of U there is the active algebra B, and R_Y there is right multiplication by h^d, d=|X| between 1 and 16. In the [normal PBW frame](../../p05_117_transverse_restriction_20261212/regular/scalar_null_117/README.md), h is the sum of the commuting square-zero y_i=i a_i r_i, up to a nonzero common scale. For b in B the coefficient of any fixed radical d-word of b h^d is b times an invertible active word times a signed and phased d!. Hence B meets the pointwise kernel trivially. The fibre of K_X need only be **contained** in that kernel. This contradiction excludes the three remaining cases.

[Signed check](endpoints.log) verifies the factorial on every radical mask without the common phase and the 65536 signed pivots in every degree. [Mask check](masks.log) independently gives 507 negative lifts and 255 high-weight cuts with 252 overlaps. This is 510 exclusions, not 762. No result requires equality of the specialized kernel with the kernel of the specialized matrix.

## Wider test for homogeneous submodules

Take any homogeneous saturated, Lorentz-equivariant strict charge submodule C of the scalar with a nonempty proper generic inventory. Now Y denotes only those **entire** levels on which there is no retained isotype. When an isotype occurs in several levels and is present in C, conservatively remove all those levels from Y. Thus C is contained in ker R_Y, with no choice of basis between equivalent copies. U/C is torsion-free by saturation, so the inclusion is injective after specialization at a nonzero null vector by the same orbit argument.

For i=0,…,8 put n_i=|Y ∩ [i,16−i]|. On the split normal the image lattice F_Y is B times the filtered functions on signs at these levels; the [harmonic-string proof](../../p05_117_transverse_restriction_20261212/regular/scalar_level_sieve/AUDIT.md) gives at radical degree k one copy of each harmonic space i with i≤k<i+n_i. The combined torus gives t weight two in t²=δ, consistent with y_i=t z_i of weight two. Equivalently the quotient map from U to the abstract image is graded, with y_I in combined weight 2|I| before the common operator degree shift. Through k≤8 the map in degree k is injective if n_i>k−i for all i≤k: all C(16,k) slots per active coefficient occur. When Y is empty there is no such restriction. Write f for the first degree not certified. C thus has no weights below 2f on this fibre.

If the highest doubled first weight of the right inventory is r, a free C would require

    2f ≤ e−(8+r),   e+(8+r) ≤ 32,    hence r+f ≤ 8.

[Coverage counts](width.log) and [independent layer dimensions](width_audit.log) agree. Of 657 positive lifts this eliminates 516 more. **141 inventory vectors remain**, with right dimension at least 34651, hence at least 2270887936 components. These are not realized modules. The graded premise matters in this wider test. There is no inference that all possible nonsplit gauge quotients of arbitrary parents fail or that a particular on-shell spectrum determines the origin data.
