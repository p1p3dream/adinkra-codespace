# The ordered product obstructs a perfect Ward pairing for the saturated presentation

**Result.** On the archived opposite traits, the null equation module and the opposite dual field module cannot be isomorphic for both radical generators a=e0 and b=e15. The rank of their ordered product differs by 256. The swap proof does not require the sign. The independent [literal preimage and swap audit](p05_full32_cartan_ordered_product_obstruction-20261203.md) now fixes it: the equation rank minus the opposite dual field rank is −256. This uses the established active simplicity of the 256-state wave, with its ordinary-resolution premise. Neither the single-generator pass nor the singular seven-dimensional restriction suffices for this conclusion.

## A divided operator on ordered-product homology

Use the actual finite free field/gauge lattice W over the normal DVR and the parity-shifted saturated equation lattice E. D:W→E is injective over the DVR, intertwines the charges, and has just 256 simple crossing divisors. Write P=ker D₀, U=im D₀=W₀/P and C=coker D₀. The first-normal map identifies P with C via x→[D j/δ] for a lift j. The radical kills P and C.

Let T=ab. On either sign a²=b²=0 and ab+ba=κδ, with κ=2 or -2, so T²=κδT. At null T₀²=0. On the full vector space H=ker T₀/im T₀ define
$$
L[x]=\big[(Tj/\delta)\bmod\delta\big],\qquad j\bmod\delta=x.
$$
Indeed if y=Tj/δ then Ty=κδy, so its reduction is a cycle. Changing j by δz changes the reduction by a T₀-boundary. Changing x by T₀z changes it by κT₀z up to another boundary. Taking y itself as the next lift gives L²=κL. Every active charge commutes with T on the full field/gauge trait by the mixed brackets, so its reduction commutes with L on H. No truncation to crossing partners is made.

Write i:P→H for the natural map and m=dim ker i. Then m=dim(P∩T₀W₀). By active simplicity, m is either 0 or 256. On the equation side let d=rank(C→T₀E₀/T₀U), where the map takes a lift and applies T₀. This map too is active-equivariant, so d is either 0 or 256. For a physical x and v=Dj/δ one has T₀v=D₀(y mod δ). Consequently T₀v lies in T₀U precisely when y mod δ belongs to P+im T₀ on the field side. In particular **d=0 iff L(iP) is contained in iP**. If m=256, then iP=0, giving d=0.

## Why m=d=0 is impossible

In the pinned charge basis take the product of the four transverse Clifford unit vectors (Γ₂+Γ₇)(Γ₃+Γ₈)(Γ₄+Γ₉)(Γ₅+Γ₁₀). The [checker](../../../scripts/offshell11/p05_full32_cartan_ordered_product_swap.py) verifies their squares and pairwise anticommutation, the signed permutation of all 32 spin labels, and commutation of the product with both null slashes. It sends e0 to e15 and e15 to e0 with coefficient +1. The inverse-transpose convention gives the same signed permutation. This is an even Spin element fixing the entire normal trait, not a rotation reversing the normal parameter. The [equivariant atlas](p05_full32_cartan_finite_atlas-20261203.md) therefore gives an automorphism of the actual gauge quotient intertwining T and T'=ba=κδ-T and preserving P. At null T'₀=-T₀ has exactly the same cycles and boundaries. On this same H, L'=κ-L by the defining division formula.

If m=d=0, iP is a copy of the simple active module and is stable under L. Its even active endomorphism L is scalar there (the split active Clifford algebra is Mat₂₅₆). Say the scalar is λ. The quadratic identity gives λ∈{0,κ}. The compact swap preserves iP and conjugates L to κ-L, forcing λ=κ-λ. This contradicts κ≠0 in characteristic zero. Thus (m,d) is either (256,0) or (0,256).

## Full rank mismatch

The two exact fibre sequences give rank(T₀|W₀)=rank(T₀|U)+m and rank(T₀|E₀)=rank(T₀|U)+d. Their difference d-m is ±256, not zero. The [opposite-transport check](p05_full32_cartan_opposite_isotropic_pair-20261203.md) carries each of the two labels to a nonzero scalar multiple of itself, so field-side ordered-product ranks are the same at both signs. Graded duality reverses the order up to sign and at null ba=-ab: neither operation changes rank. Thus even without fixing the proposed physical normalization there is no invertible two-generator Ward comparison E₊→W₋^dual at null, hence no regular, everywhere perfect comparison of that kind on the punctured base.

This **does not** alter the simple solution spectrum, the saturated equation subbundle, or the finite-sector Ward calculations. It excludes a nondegenerate supersymmetric variational identification for these field and equation modules; it does not exclude other presentations, additional auxiliaries, or all supergravity actions. The separate literal certificate gives m=256 and d=0, without a second ordered-rank scan. [Binding and exact swap columns](p05_full32_cartan_ordered_product_swap-20261203.json).

**Multiplicity check and design constraint.** The same argument can be stated without resolving the two possibilities. Set V=iP and F=V+LV in H. The quotient dimension dim(F/V) is d by the formula for T₀v. Both the active algebra and the compact swap preserve F; L preserves F since L²=κL. The swap exchanges the two eigenspaces of L in F. They have equal dimension, and each is a module for the split active Clifford algebra. Hence the active multiplicity of F is even. Rank equality would force d=m, making dim F=dim P−m+d=dim P. For one physical active simple this is impossible. This explains why merely adding units to the presentation while preserving the same free trait, charge relations, simple crossing, active wave and swap cannot cure this obstruction. It is not a proposal to double the physical spectrum.
