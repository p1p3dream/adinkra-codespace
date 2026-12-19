# Both halves of the charge algebra exclude all four boundary inventories

**Necessary bound: generic field rank at least 660 × 65536 = 43,253,760** (both parities). This supersedes the lower bound in [FACE](../FACE.md), not its calculations. It is not an existence or irreducibility theorem at 660.

Work locally over characteristic zero at the momentum origin with algebraic Lorentz covariance as in [COMPONENTS](../COMPONENTS.md). Require strict translation brackets **on the actual gauge quotient M**, not just on its generic fibre. Require the ordinary parameter Tor groups in degrees 1,2,3 (11+55+32, 11, 1), zero higher, and the ordinary charge-stable 583 inside M₀. Write A=M₀/583, with the ordinary spin types understood. Require the exterior head A/(Σ A) to have only the types 1,32,320,165, in any multiplicities. This holds for the four stated unconstrained parents. No gauge-superfield resolution, free quotient, action, or choice of splitting of physical representatives is required.

## Two opposite rank demands

[Inventory reconciliation](../reconcile.log) leaves exactly four cases through 659. Their Spin(10) multiplicities are

    a·1 + b·10 + 2·10 ⊗ (16 + conjugate 16),
    (a,b) = (1,0), (2,0), (2,1), (3,1).

Write V for the transverse Spin(9) spinor 16. Let W_h denote the doubled first-weight h space of M₀* with ordinary transposed actions. At heights above 4 it agrees with A*. The generic simple has first-weight 8 and 7 spaces of characters 1 and V on the common transverse torus (all eight positive half-spin weights, then one hole or one new factor). The displayed multiplicity has 3 and 2 spaces 2V and b·1. All vertex corrections are lower. Thus

    W₁₂=0,   W₁₁=2V,   W₁₀=2(V ⊗ V) + b·1.

The [character check](obstruction.log) binds both inventory and head data to the saved files. The transverse torus has full rank for Spin(9); the heights do not identify a physical wave.

Write D⁺ and D⁻ for the origin actions of the +1 and −1 charge spaces, each V. For either sign choose a unit q in that half and a momentum direction normalizing its square to t. The null vector components pair the separate halves nondegenerately by the vector bracket and non-null invertibility. The two signs need not use the same momentum direction. On W₁₁ the first derivative F of the lifted transposed charge satisfies

    D(q)F(q) + F(q)D(q) = I.

Indeed lift the charge to a minimal free component cover over the local ring. Its square defect on the cover factors through the incoming map, zero at order zero. The linear part of that map has field output of absolute first weight at most 2+2=4 (parameter Tor₁ and momentum respectively). Its transpose kills W₁₁. Equivariant lifts to the needed order exist by splitting finite spin spaces. This argument takes place before any base change along a line. With the ordinary transpose on dual spaces, the symmetric bracket is unchanged.

It follows that D⁻(q) is injective from W₁₁ and D⁺(q) is onto W₁₁ from W₁₀: the other compositions factor through W₁₂. At order zero all labels anticommute. Hence D⁺ kills the **joint** image L of

    V ⊗ W₁₁ → W₁₀,   x ⊗ w ↦ D⁻(x)w,

since it kills W₁₁. We bound the remaining room for D⁺.

## Three grades in L

Embed A* into the dual of the free exterior cover on its actual head. This is an actual injection: lift the head equivariantly, use nilpotence of the charge ideal to generate, then dualize. There is no replacement of actual cycles by graded cycles. At height 11 there are only positive exterior factors and the last slot is at its maximum by [the face argument](../FACE.md). The scalar projection vanishes, and so do all spinor projections by the [absent 462 test](../spin_face.log). Thus the only possible components of an intertwiner from V to W₁₁ are

    Λ⁸V ⊗ V   (one 320),    Λ⁹V ⊗ 36   (at most one 165).

The copies here are head copies, bounded by the actual constituent counts of A. Projection to each head separately commutes with exterior contractions. The two Hom dimensions are 4 and 3, respectively: use V⊗V = 1+9+36+84+126 and V⊗36 = 16+128+432. The former five types are called Clifford grades 0 through 4.

For a top map T and grade r the test on an elementary Clifford product g of that grade is

    C_g(T) = Σ_j ι_(g e_j) T(e_j).

The grade is irreducible, so a kernel of the joint contraction on that grade would give a nonzero combination T of the two top copies with C_g(T)=0. Here are the bounds:

* **Grade 4 contributes both copies.** Suppose the 126 vanishes on T. Project to any final coordinate and insert k−1 arbitrary arguments in the k-form (k=8 or 9). In the two remaining slots the symmetric part then lies in the span of I and the nine symmetric gamma matrices. Its restriction to the square of the span of the inserted arguments vanishes by alternation. On a generic seven-plane this restriction is injective on those ten matrices: [direct Gram](seven.log) has eight positive diagonal entries and a 2-by-2 block of determinant 48; [different plane and frame](slice.log) gives rank ten. Hence this symmetric part vanishes identically by polynomiality. In particular ι_q T(q)=0 for all q, contradicting injectivity of D⁻(q) for any unit q, since a nonzero T is an embedding.
* **Grade 3 contributes both copies; grade 2 contributes at least one.** On the four-dimensional 320 Hom space the two tests have ranks at least 4 and 3 respectively. On the three-dimensional 165 Hom space they both have rank at least 3. Thus the kernel on the entire Hom sum has dimension at most zero and one, respectively. The same is true on any two-plane, even with mixing.

For reproducibility take the invariant eight-form Ω in [the earlier construction](README.md), g_I the ordered Clifford monomials, F_empty=Ω and F_I=g_I·Ω (infinitesimal action on all exterior slots) otherwise. Use the four sums Σ F_I ⊗ g_I v over grades 0,1,3,4. For the 165 projection index its last slot by an orthogonal grade-two monomial a. Use Σ (g_I a v)∧F_I and Σ (a g_I v)∧F_I, counting the coincident grade-zero choice once. The sums and final adjoint slot are equivariant by orthogonal contraction. Spanning is not presumed: the computed ranks meet the upper bounds for grade 3. [First frame](opposite.log), [adjoint calculation](allforms.log) use integral Grams reduced at 65521. [Second frame](audit-ranks.log) uses binary signed matrices, different test monomials, selected output components, contraction moved through exterior multiplication, and direct coordinate pivots at 32003. Only nonzero minors are used for characteristic-zero lower bounds. The symmetric-plane proof is needed because grade 4 alone has a kernel before imposing the square equation.

## Contradiction

W₁₀/L has only singlets, vectors 9 and **at most one** adjoint 36. At fixed q, equivariance sends every singlet and vector into two copies of

    B(q) = span(q, γ₁q, ..., γ₉q),   dim B(q) ≤ 10.

Indeed each intertwiner occurs once in End(V). The same multiplicity-one statement for 36 makes its image lie in V tensor **one** multiplicity line. Therefore D⁺(q) has rank at most 16+10=26, less than 32. Equivalently, apply a nonzero functional killing that line to the two output copies: the remaining map must surject onto V but has image in B(q). In the explicit unit frame [seven.rs](seven.rs) gives the stronger bound 25. This excludes all four inventories, not just the original plane.

The result needs no extrapolation from one failed choice. [Intermediate descent](PROLONG.md) and [middle contraction](MIDDLE.md) are separate diagnostics. No conclusion here excludes other heads, changed vertex data or arbitrary constrained compensators. The 256 nonzero-null states, the 583 origin comparison, and the matched-image defect 329273 are distinct.
