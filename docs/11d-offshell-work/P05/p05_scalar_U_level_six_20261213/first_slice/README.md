# An origin obstruction for one generic symmetry type, with arbitrary parent

## Statement

Take any finite linear complex of Lorentz-covariant component spaces

    parameters  →  fields  →  equations

regular at zero momentum, with free raw fields and an equation list torsion-free along a generic non-null line through zero. The complex is over the eleven momentum variables; work in characteristic zero after complexification. Suppose the **actual** generic field quotient by the incoming gauge image is nonzero and admits the strict 32-supercharge translation algebra, covariantly under Spin(10) at non-null momentum. It suffices to have strict closure modulo gauge. No invariant kinetic pairing, free field quotient, specific raw superfield, or assumption of a single gauge stage is needed.

If the specialized field cohomology at zero has dimension at most 583, the generic field quotient must contain **at least two distinct Spin(10) multiplicity types even after grouping outer-conjugate partners**. Multiple copies of just one type or of just one conjugate pair cannot suffice. In fact the argument works for a bound strictly below 660.

Here a type is an irreducible of the multiplicity space left after removing the simple module for all 32 charges. It is not one individual Lorentz component or a count of on-shell multiplets. The criterion of 583 is drawn from the [ordinary component complex](../../p05_117_origin_ordinary_comparator_20261209/README.md); it is an extra requirement, not a consequence of a 256-state nonzero-null spectrum.

## Reduction to two families, without a dimension cutoff

Over the generic non-null line the charge algebra is a matrix algebra after scalar extension. The simple module S has character exterior algebra of a Spin(10) half-spinor, since the charge label splits into a pair of dual maximal isotropic halves. Matrix units give field character χ=S N for a genuine Spin(10) character N. The charge spin action is unique up to multiplicity action; there is no continuous spin character ambiguity.

On this line the [saturation argument](../spinor/VERTEX.md) gives Res V₀ = χ + E, where V₀ is the actual field quotient at zero and E is a Spin(10) submodule of the specialized cohomology. In particular dim E < 660. The lift reversing the line identifies the character of the generic quotient with its outer reflection. This also holds for N by cancellation of S, whose exterior character is invariant under dualizing the half-spinor. The same reflection preserves E.

Use doubled orthogonal coordinates. No constituent of E has maximum first coordinate ≥8. Indeed in D₅ Dynkin labels d the doubled first coordinate is 2(d₁+d₂+d₃)+d₄+d₅. Reduce labels until the coordinate is 8 or 9. Dimensions cannot increase by the Weyl product. The two boundary minima over all nonnegative labels are 660 and 7920 ([exact count](tail.log)).

Suppose N has just one outer orbit, of doubled highest weight (n,a,b,c,±d). The maximum doubled first coordinate of S is 8: in the exterior algebra choose the eight positive-first weights and none of the others. That space is a singlet for the transverse D₄. Consequently the weight-(n+8) space of χ has precisely the D₄ tail(s) (a,b,c,±d), with the same multiplicities. This highest face follows also by lowering: only simple roots not involving the first coordinate can occur. Since E cannot reach that weight, this must be the restriction of a genuine B₄ character, by the Spin(9) commuting with that weight circle in Spin(11). These are weight centralizers, not a change to null momentum.

For doubled B₄ highest y the D₄ weights in the restriction fill the independent interlacing intervals [y₂,y₁], [y₃,y₂], [y₄,y₃], [−y₄,y₄] in steps of two, once each. All multiplicities are nonnegative. To have only one outer orbit, the first three intervals must be singletons and the last must contain only one absolute value. Thus y is either (0,0,0,0) or (1,1,1,1). No number of repeated copies evades this test. The only candidates are

    n even: (n,0,0,0,0);
    n odd:  (n,1,1,1,1) plus (n,1,1,1,−1).

## The two families fail below the top

Read the virtual B₅ character coefficient of χ at the following rows per copy of the orbit. The price is the smallest dimension of a reflection orbit of D₅ contributors to that coefficient of E.

| n | row λ | coefficient | minimum price |
|---|---|---:|---:|
| 0 | (6,2,0,0,0) | −1 | 1386 |
| 1 | (5,1,1,1,1) | −1 | 1440 |
| even ≥2 | (n+6,0,0,0,0) | −1 | ≥660 |
| odd ≥3 | (n+5,0,0,0,0) | −1 | ≥660 |

For the last two rows the first coordinate alone forces the price. For the first two use all dominant λ+2ε for five bits ε, as follows by multiplying the D₅ Weyl numerator by the missing short-root factors. A positive last coordinate costs both signs.

[Independent alternant check](audit.rs): let m be the weight multiplicities of S. For each signed partner μ in N, sum over the 1920 even-sign permutations w and all five-sign vectors s:

    Σ det(w) product(sᵢ) m(λ+ρ_B − w(μ+ρ_D) − s),
    ρ_B=(9,7,5,3,1), ρ_D=(8,6,4,2,0).

This is the B₅ alternant coefficient because the last five signs supply exactly the short-root denominator. [Output](audit.log) checks n=0,1,2,3. For even n≥2 or odd n≥3 the first coordinate of λ+ρ_B is ≥17. Every other coordinate of μ+ρ_D has absolute value at most 7, and the first coordinate of a weight of S plus a short-root shift has absolute value at most 9. Thus w must fix the first coordinate with positive sign. For those terms n cancels exactly. The last two evaluations therefore cover the entire infinite tails, not a numerical extrapolation. [The forward check](family.rs) instead builds S in the other chirality by exterior recursion and folds shifted weights to dominant position.

Every row contradicts nonnegativity of V₀. E cannot contribute and repeating an orbit only multiplies the negative coefficient.

## Consequence and boundary

Under the hypotheses, the generic representation splits under the combined charge and massive little-group action. Even a rational invariant separation of different outer orbits can be made using the generic isotypic projectors: a change of spin frame acts by the stabilizer, and the other sign of the normalizing square root gives the outer automorphism. Grouping by orbit removes this ambiguity. No regularity at the null cone or origin follows for these projectors.

This rules out generic single-type irreducibility with the stipulated vertex budget. It is **not** a decision about indecomposable local extensions of distinct types, about pure-gauge removability of their submodules, or about a theory specified only by its nonzero-null wave. It uses neither the paired kinetic argument nor the selected-117 rank tests. In particular it does not impose the 583 criterion on the matched defect 329273.
