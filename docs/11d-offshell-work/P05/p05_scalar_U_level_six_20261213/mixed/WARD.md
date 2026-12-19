# A one-wave obstruction for all literal gauge quotients of the 11D scalar

**Claim under the following hypotheses.** There is no regular Lorentz-invariant, all-32 Ward kinetic pairing on a literal gauge quotient of the unconstrained scalar whose field kernel at nonzero null momentum is exactly the ordinary 256. This excludes even an attempt to tolerate a higher-order zero. It includes mixed-level generators, moving multiplicity subspaces, any number of generic types, and nonsplit quotients. It does not ask for a supersymmetric projector.

## Contract

* Linear theory, characteristic zero after complexification. At the two momentum signs take an actual even quotient of the single scalar U, regular on the unramified transverse DVR. All geometric charges and rotations descend. Use ordinary field specialization after quotient, with no extra derived corrections. Require the field quotient torsion-free on the trait, not free at the momentum origin. The same argument applies to a quotient first made torsion-free if the tested wave survives unchanged there.
* The even pairing is regular on the fields at opposite momenta, invariant under their common little group **including null rotations**, with the [graded Ward law](../../p05_full32_scalar_opposite_ward-20261203.md). Its kernel is measured on actual fields modulo gauge, not on a constrained subspace. A kernel of the required kind is the active Clifford simple A of dimension 256, carrying 44+84+128 under Spin(9). No nondegenerate metric on the auxiliary sector, positivity, kinetic order or equation-level adjoint assumption is used.
* This is **not** an obstruction to a charge module as such, or to equations with an independent target. It does not decide a constrained parent, the spinor plus three-form parent, a derived gauge complex with different physical specialization, or strict 11D off-shell irreducibility in general.

## 1. The rank that would be required

Write H for the regular scalar Clifford module, generated from the top theta form. At nonzero null p the active algebra B=End(A) has dimension D=65536, and H₀ has ordered words B times the exterior monomials of the 16 radical charges r. Work in the signed coordinates of the [slice calculation](../../p05_117_transverse_restriction_20261212/regular/scalar_null_117/README.md). Put y_i=i a_i r_i for active generators a_i of square one, y_J their commuting products, and h=Σy_i. At null y_i²=0. The subscript 0 here means the special fibre on the normal trait, **not** the momentum origin.

Generically the field quotient has rank D n for some positive integer n, by the 32-charge matrix algebra. Surjectivity at both signs preserves the rank of the pulled-back kinetic at null. The required rank is therefore

    D n − 256,  not divisible by D.                                      (1)

Write ℓ(v)=K(1,v) on H₀, where 1 is the top-form cyclic vector. The Ward law moves the first word onto the second slot. For a word of length m in the negative slot it reverses the word, with sign (−1)^(m(m+1)/2) in the cited convention. Equivalently use the graded anti-isomorphism between opposite Clifford algebras, multiplying each charge by −1. It preserves radical length and takes y_J on the opposite side to a sign times y_J depending only on |J|. Thus the pullback has the same rank as (u,v) ↦ ℓ(uv) on the positive algebra. The top form is invariant so ℓ is little-group invariant.

Let d be the largest radical length on which ℓ is nonzero. If ℓ=0 then (1) already fails. Lengths whose sum exceeds d do not pair. The cut after length q−1 on the left and d−q on the right gives the upper bound D times

    C(d) = min_q [Σ_{i<q} binom(16,i) + Σ_{j<d+1−q} binom(16,j)]
         = Σ_{i=0}^d min(binom(16,i),binom(16,d−i)).

The balanced cut realizes the minimum, by monotonicity up to the middle and binomial symmetry.

**Full leading rank lemma.** If ℓ(b y_J)=c tr(b) for every |J|=d, with c nonzero and b in B, the rank equals D C(d). Indeed, on lengths i,d−i the matrix factors into the trace pairing on B and the disjointness matrix on subsets. Moving the second active coefficient through y_I applies a fixed invertible automorphism for each row I. The disjointness matrix has full rectangular rank: complement its columns and use the incidence map from degree i to 16−d+i (transpose first if i>d−i). The Boolean raising strings give injectivity up through the complementary degree. Equivalently the harmonic pivots are binom(16−i−j,d−i−j), 0≤j≤i. Full minors on the antidiagonal join triangularly, independent of any lower coefficients. This contradicts (1).

## 2. Lengths 9 to 16

Use the antisymmetrized PBW identification. On the dual exterior algebra the nilpotent radical of the parabolic fixing the null **line** sends radial covectors to active ones. The stabilizer of the **vector** contains this entire radical and Spin(9). In bidegree (active i, radial d), invariance requires i≥d, with i+d even. Indeed a fixed vector is killed by the positive radical roots and the transverse raising operators, and has zero transverse weight. It is a B5 highest vector of weight ((i−d)/2,0,0,0,0) in Λ^(i+d) of the spinor. Conversely such a highest vector is fixed by the vector stabilizer's connected group. The boost is used for bookkeeping only; boost invariance is not imposed. The bidegrees separate because the shear shifts all of them by the same step at fixed total degree.

For d≥9 the multiplicity is exactly one if i=d and zero otherwise. This is a 20-entry exterior character computation: see invariants.rs (complement degree, Newton recurrence) and shear_audit.rs (literal subsets and positive-root denominator). The unique functional is the identity contraction of the two exterior d-spaces: on matched active and radial indices it is constant up to the fixed ordering sign. It is invariant because the active-to-radial shear matrices are symmetric in these common frames, while an extra alternating pair is antisymmetric. Equivalently it is a power of the invariant cross two-form on the dual. In the y coordinates this is precisely the full leading rank lemma. Hence d≤8.

## 3. Which low envelopes can be relevant?

Use doubled orthogonal weights. Let w be the largest first coordinate in the right multiplicity N, dimension n. As explained in [the type test](README.md), the field has a weight with first coordinate 8+w, requiring at least w radical labels at each momentum sign to pair. It is not in A. Thus 2w≤d. Also n≤C(d)≤3214 by (1). The ordinary kernel requires an active match in N restricted to Spin(9), which forces w≥2; consequently d≥4.

In the scalar oscillator census, let j be the smaller complementary Fock level of a type. The only package satisfying the width and size bounds with j>w is the pair of 672s at levels 5 and 11. See sieve.log, direct.log and the independent highest-vector enumeration. The two signs occur together: on the unramified normal fraction field the ten-dimensional orthogonal complement of p has discriminant in the class of the normal parameter. Splitting it exchanges the spin nodes. The charge simple's rotation action is fixed by the canonical bivector implementer, so this exchange acts on the remaining multiplicities. We are not selecting a single sheet after a ramified base change.

**Eliminate that exception.** After removing the active matrix algebra, the generic transverse character is A tensor N and the required null rank character is this character minus the trivial line. The cuts used for C(d) are also character inequalities: move active generators by Ward, remove the common active simple, and bound each isotypic rank by the low layers on both sides. The dual and opposite signs do not change Spin(9) characters. The raw layer i now has character A* tensor Λ^i L for L the 16. Each 672 restricts to doubled weight (3,3,3,3); tensoring with A gives one copy of τ=(4,4,4,4). The multiplicities of τ in layers 0 through 4 are 0,0,0,0,1. The cut with lengths ≤3 and ≤4 can therefore supply **one** copy at most, not the two needed. See exceptional.log. This step uses the representation, not a kinetic scalar measurement.

We conclude that every generic type present has j≤k=floor(d/2). The quotient therefore factors through the saturated scalar projection onto **all** levels 0 through k and their complements. This follows by inclusion of generic kernels and intersection with the actual scalar lattice. No splitting is required on the special fibre.

## 4. Both gauge images constrain the same leading functional

For fixed b in B and |J|=d, the linear functional J ↦ ℓ(b y_J) lies in the span of the constant and the single-index incidences 1_{s in J}. To see this, restrict raw degree d to the complete low envelope just obtained. In harmonic degree i the number of supporting slices is 2(k+1−i). Its last possible filtration degree is therefore 2k+1−i by the [Boolean string argument](../../p05_117_transverse_restriction_20261212/regular/scalar_level_sieve/AUDIT.md). At d=2k+1 only harmonic zero survives; at d=2k only zero and one survive. The constant and incidence functions are exactly this space on d-subsets. This is linear algebra on the scalar sign cube and does not assume permutation symmetry of the quotient.

On the negative side use K(−,1) and reverse the word by Ward. This gives the same incidence bound on ℓ(y_J b), since the opposite active word transformation is invertible and independent of J. Write b=a_H in the orthogonal active basis. Only even |H| can occur. Commuting b through y_J adds the factor (−1)^|J∩H|. Thus a function and its product by that character must **both** be affine on the d-slice.

* For 4≤|H|≤12 this forces zero. The two incidence matrices together have rank 32. Independently, write the functions as Σ_{j in J}u_j and Σ_{j in J}v_j (d>0). On each intersection parity the sum of u−v or u+v vanishes. At a fixed admissible intersection size exchange indices within each group to force the corresponding coefficients constant within the group. Two distinct intersection sizes of each parity force both constants zero. All ranges are checked in shear_audit.rs.
* For |H|=2,14 take the first incidence moments by summing over J containing s. They are proportional to ℓ(b h^(d−1) y_s). Polarizing y_s=i a_s r_s gives a Spin(9)-equivariant tensor from Sym²L to the dual of Λ^|H|L. But Sym²L=1+9+126 and Λ²L≅Λ¹⁴L=36+84 have no match. The moments vanish, hence so does the affine function by full incidence rank.
* For |H|=0,16 the same argument gives only the invariant metric, hence a constant function. The |H|=16 constant is forbidden by a null shear. In active/radial exterior coordinates it is the complementary-index volume functional in bidegree (16−d,d). Apply a shear a_i ↦ γ_i r_i with eight diagonal signs + and eight − to a disjoint word with 17−d active slots and the remaining slots radial. Reordering to the oriented volume gives the same sign for every replacement apart from γ_i. Taking the first 17−d indices active gives sum d−1 ≠ 0. No other bidegree contributes to this variation. Such a diagonal shear is the ninth symmetric gamma in the transverse frame.

Only the scalar trace remains. It is nonzero by definition of d. The full leading rank lemma contradicts (1), completing the argument.

## Boundary and diagnostics

The combined argument uses two-sided gauge descent and null little-group covariance, not a generic rank test alone. It needs neither the 117-specific equation map nor the previous determinant parity argument. The 256 here is a required kinetic kernel; 583 counts a different ordinary vertex problem and 329273 a matched-image length. The ordinary +2 component / −4 raw normalization is unchanged.

[Audit guide](CHECKS.md). This result does not rule out a larger kernel with gauge cohomology computed differently, nonlocal changes of variables, a different source, or a different equation target.
