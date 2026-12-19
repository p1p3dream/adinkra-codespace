# Which scalar constraints restore one ordinary wave?

**Decision for complete levels.** In the scalar PBW order, constrain away any union of entire complementary Fock levels, then take the whole 117 projection with the inherited image lattice. Exactly 64 of 256 choices contain a correctly graded ordinary active 256 in the null radical kernel. The criterion is:

    constrain levels 2 and 14; do not constrain levels 1 and 15.

The other six switches do not affect this multiplicity. **None** gives the marked standalone equation module with its simple wave normal. This is not a search over arbitrary subspaces inside a Fock degree or mixtures of equivalent types.

## Family

Use the [notation and coordinate proof](../scalar_constrained_117/README.md) with null parameter δ, t²=δ and h=Σ yᵢ. Write X={3,13}. Select a subset Y of the other complementary pairs indexed by 0,1,2,4,5,6,7 and the single middle level 8. Regard Y below as the expanded set of individual counts. Define

    E(Y) = ker(F_{X ∪ Y} → F_Y) = N_Y / N_{X ∪ Y} ⊂ F_X.

Take F_empty=0. Complement-stable level sets are invariant generically: the massive polarization defines the exterior degrees up to simultaneous duality. Over the split field the two half-spin spaces are inequivalent and the degree projections are independent of frames. Exchanging polarizations exchanges complementary degrees, so the sums descend. All constraints are imposed before specialization; E(Y) is free on the DVR. Each E(Y) has the same generic joint type and the same generic simplicity over the unsplit field. This test concerns integral position, not generic type.

## Four strings

Let Dⱼ be the space of square-free degree-j harmonic polynomials in the signs (killed by the sum of formal partial derivatives). Its dimension is binom(16,j)−binom(16,j−1). Its test vector is the product of j disjoint differences (z₁−z₂)…(z₂ⱼ₋₁−z₂ⱼ). The [elementary proof](AUDIT.md) explains why these spaces give the filtered bases. On the slice of s negatives, Dⱼ occurs once for j ≤ min(s,16−s), otherwise not at all.

For j=0,1,2,3 define

    nⱼ = #{s in Y : j ≤ min(s,16−s)},    dⱼ = j+nⱼ.
    Pⱼ(h) = product over those s of (h−(16−2s)t).

These polynomials use only δ and h because roots pair, except for a possible zero. In the function factor of E(Y) each Dⱼ contributes two copies:

    Pⱼ(h) Dⱼ(y),      h Pⱼ(h) Dⱼ(y),

in degrees dⱼ and dⱼ+1. Indeed vanishing on each required slice forces divisibility in the monic polynomial basis by the corresponding linear factor, successively over the integral domain. Two remaining slice values give exactly these two free generators per harmonic basis vector. Higher j give no kernel. On X the generators are the harmonic values times t to the indicated degrees and nonzero constant factors on each representative, opposite signs determined by parity. In particular, h carries each lower copy isomorphically to its upper and kills the upper at null since h²=100δ on X.

## All radical charges

A socle vector must lie in the upper copies by the h test. Multiplication by a sign takes harmonic j only to j−1,j,j+1 on the three-negative orbit. Both available adjacent components are nonzero for some sign: multiply the test vector by a new disjoint difference to reach j+1, and transpose this argument for j−1. Coordinate multiplication on the t-scaled upper copy has coefficient of order t^(1+dⱼ−dₖ) into the adjacent upper k, because adjacent d values differ by one. It lands in the upper copy there by complement parity. Into the same j it goes to the lower copy with order t². Thus an adjacent arrow survives precisely when dₖ=dⱼ+1. This tests all sixteen labels: each left radical action differs from its coordinate multiplication by an invertible active coefficient operation. The common kernel in the function factor is permutation invariant, so distinct irreducible Dⱼ cannot cancel one another.

Consequently the socle consists exactly of upper copies at strict local maxima of the list d, ignoring nonexistent neighbors. The first three switches determine d up to a common additive shift. The [independent signed evaluation](check_arrows.log) verifies the adjacent tests and uses the actual root values.

## Rotation and grading

The Dⱼ are bookkeeping spaces for permutations, not asserted Spin(9) modules. The **upper peak with its B coefficients** is invariant under active charges and transverse rotations. To see this, toggle a constraint s<3. From constrained to unconstrained use inclusion; the map back is multiplication by h²−(16−2s)²δ on X. At null inclusion is invertible on the two copies for j>s and zero for j≤s; the reverse map is invertible for j≤s and zero otherwise. Both are even intertwiners. At a peak j the absent switch j−1 and present switch j thus realize its two copies by intersecting the appropriate incoming images, ignoring endpoints. Multiplication by h takes their image to the upper peak. Toggling any other switch transports that peak isomorphically in one direction. High switches act uniformly, including multiplication by h for the middle level (an isomorphism onto its image lattice).

It suffices to evaluate each peak with exactly switches j,…,2 on, none if j=3. Its upper copy is then the unique highest degree 7−j. Right multiplication by h^(7−2j) from PBW degree j surjects onto it: on harmonic j this reaches the leading monic term of h Pⱼ(h). Its kernel contains h times degree j−1 by the monic relation of total degree 8−2j for h on the union. Here the source is the unrestricted square-free degree j, and h from degree j−1 is injective there. Dimensions give exactly the stated kernel (empty for j=0). Since h is even, the resulting active multiplicity character is

    A* ⊗ (ΛʲL − Λʲ⁻¹L),

with source parities j and j−1, respectively. Use Λ⁻¹=0. The [two parity-resolved character tests](../scalar_constrained_117/graded.log) give even active counts 0,0,1,1 before subtraction and no odd matches. Thus only peak 2 contributes, exactly once. It requires switch 1 absent and 2 present. It is at maximum degree for both surviving low masks, so null shears act trivially there.

## Consequence for the marked construction

Of the eight low masks, 100 and 101 (bits ordered 2,1,0) survive. Their degree spreads, including the upper copy, are 3 and 2. In particular I⁴ E(Y)₀=0 for the null radical ideal I. For **any** generically invertible equivariant equation arrow with just the ordinary simple cokernel killed by δ, the equation fibre J₀ satisfies I J₀ ⊂ image(E(Y)₀) and hence I⁵ J₀=0. The [marked five-label survivor](../special/support.log) excludes this for the archived standalone carrier. The other 192 choices fail already on the field kernel.

This rules out the entire complete-level family as an identification with the marked pair. It does not exclude other constraints, general gauge complexes or a different physical realization. The [kinetic argument for mask 100](../scalar_constrained_117/RESPONSE.md) uses filtration depth three and is not inferred for 101 from this sieve. The 256 representation here, the 583 ordinary origin count and the 329273 matched defect remain different. No normalization or physical computation was changed.
