# The gauge rank lost at the momentum origin

**Scalar-parent theorem.** Let U be the unconstrained 11D scalar with 32 odd coordinates and the geometric supercharges. Consider a finite linear complex, regular at momentum zero,

    parameters  --G-->  U  --D-->  Y,          DG = 0.

Use characteristic zero, complexifying real fields. Assume algebraic Spin(11) covariance, invariance of im G under all the charges, and the induced charge action on the solution space modulo gauge. Y is a free component list, or at least torsion-free on restricting to the non-null line used below. The physical origin test here is **literal specialization**, H₀=ker D(0)/im G(0), not the fibre of polynomial cohomology. G can have arbitrary relations, with or without further stages. No kinetic pairing or freeness of coker G is required.

* For **every proper, generically nonzero** field reduction of U, the dimension of H₀ is at least **5940**. For the single generic 120 the bound improves to **272644**. These are lower bounds, not predictions of a measured spectrum.
* Neither endpoint can give the [ordinary zero-momentum representation](../../p05_117_origin_ordinary_comparator_20261209/README.md) either. In particular no such complex has exactly Sym²V ⊕ Λ³V ⊕ V⊗Σ at zero (dimension 583).

The 583 test is an additional physical criterion. It is not a definition of irreducibility and it does not follow merely from the 256 states at nonzero null momentum. This result says nothing by itself about the matched-image defect 329273.

## Why a gauge loss is visible in the equations

Restrict to p=t e₀ over the DVR C[[t]]. The generic rank on this line agrees with the full generic one by algebraic covariance: rotating the line covers the non-null open set. Let L=im G, and let L' be its saturation on this line. Then L' is a direct summand as a module. It is preserved by Spin(10), the stabilizer of e₀. Torsion-freeness of Y on the line gives D L'=0. Thus

    E = red(L') / im G(0)  ⊂  H₀,
    dim E = rank G(generic) − rank G(0).

Here red means image in U(0). This is a bound on the **actual** complex, not a proposal to replace the gauge image by a saturated one. The argument does not require D to be generically injective after gauge. If Y itself has line torsion the inference can fail, as for G=t and D the reduction map to O/(t).

Write χ for the Spin(10) character of the generic quotient and V₀=U(0)/im G(0). Since U/L' is free over the line, its character is constant by weight-space splitting. Hence

    Res V₀ = χ + E,           0 ≤ V₀ ≤ U(0) as Spin(11) characters.       (1)

Both χ and E are invariant under the outer reflection of Spin(10): a spin lift reversing e₀ and one spatial axis interchanges t and −t, inducing the outer reflection. Equivalently apply this symmetry to the saturation and its special fibre. No freeness at the origin has been inserted into (1).

## A finite certificate

Use doubled orthogonal weights, D₅ for Spin(10) and B₅ for Spin(11). The [scalar character computation](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md) identifies U generically with the full matrix algebra of the simple S of dimension 65536. Here S is the exterior algebra of a half-spinor of Spin(10). Every quotient stable under the charges and this stabilizer has character S times a subcharacter of S*. This follows by matrix units, not by assuming a choice of invariant basis of fields. The outer reflection preserves S and pairs the conjugate multiplicities in the subcharacter (the character ring embeds in a Laurent domain). There are 15 packages and 165888 inventories including the two endpoints.

Let b_λ(X) denote the virtual B₅ coefficient for an outer-invariant D₅ character X. With ε running over five bits and m the D₅ highest multiplicity,

    b_λ(X) = Σ_ε (−1)^|ε| m_{λ+2ε}(X).

Ignore nondominant neighbours. To derive this, multiply the D₅ alternant by the five missing short-root factors (e^{eᵢ/2}−e^{−eᵢ/2}) and read the coefficient at λ+ρ_B. In doubled coordinates ρ_B−ρ_D=(1,1,1,1,1). The neighbours before removal of ρ_D are nonnegative and decreasing, with ties singular. Only the nonnegative last-coordinate representative contributes. A positive last coordinate costs both conjugates in the dimension.

For each test row λ price the cheapest possible contributor of either sign to b_λ(E):

    c_λ = min_{dominant μ=λ+2ε} (1 + [μ₅>0]) dim_D μ.

If dim E < c_λ, equation (1) forces 0 ≤ b_λ(χ) ≤ b_λ(U). [budget.log](budget.log) gives 27 explicit inequalities, in [this package order](../mixed/sieve.log), each costing at least 5940. Their common integer box has only zero and the full inventory. The test covers reducible and moving multiplicity spaces, not just one type. There is no assumption that the bound is attained.

[vertex_audit.rs](vertex_audit.rs) independently obtains the packages from the other chirality, uses shifted D₅ orbit signs and triangular inverse branching rather than the short-root fold, checks every published coefficient and price, and cuts the inventory box by intervals in reverse order. Its survivors have right dimensions 0 and 65536. Removing the only 5940 cut lets the one-singlet inventory through the other 26 constraints.

For S times the 120, [origin.log](origin.log) gives ten negative rows and integer prices. For each deficit d_λ one needs at least d_λ positive-neighbour multiplicities from E. Multiply by the listed prices, sum over rows, and bound the price charged to each outer orbit by its dimension. [Independent check](vertex_audit.log): 62 possible positive contributors, 10 tight, total forced dimension ≥272644. The argument uses only necessary inequalities.

## Endpoints and controls

At full generic field rank G is identically zero, so H₀ is a charge submodule of U(0). At zero generic field rank D vanishes on the line, hence at zero, so H₀ is a quotient of U(0). In the latter case dualize. Each case would require a submodule containing a 65 in U(0) or its dual. The 65 occurs once in the entire scalar (also checked by inverse branching), hence at degree 16 by exterior duality and self-duality. The same is true on the dual scalar, where complementary degree identifies wedge with contraction up to signs.

Any nonzero 16-form generates at least 65536 dimensions under contractions. Pick any nonzero word of support I. Restrict to the 16 coordinates in I after contracting by each subset of I. All other initial words give zero there and the complementary outputs form a basis. This contradicts 583. In [controls.log](controls.log) the ascending contraction order gives 32640 negative pivots, not half: the signed imbalance is Σ_j (−1)^{j(j−1)/2} [x^j](1−x²)^8 = 256. The first draft control assumed a balanced sign count; the pivot rank does not depend on that count.

The [4D control](../../p05_117_transverse_restriction_20261212/regular/controls4/README.md) is different. On a non-null line the two chiral shifts of a vector prepotential have zero intersection generically and one common constant at zero. Equation (1) has an extra **one singlet**, not a large unavoidable cost. The known component rank losses are one for the vector and eight for old minimal. A ban on free quotients alone would not see the distinction.

## Limits

A different parent, additional independent field slots, constraints before taking the quotient, a target with line torsion, or a different rule for physical states at p=0 needs a separate argument. This does not reject a theory just for organizing its superfields differently. In particular the [strict Ward obstruction](NORMAL.md) concerns a different test at nonzero null momentum. Neither is an unconditional no-go theorem for strict off-shell representations.
