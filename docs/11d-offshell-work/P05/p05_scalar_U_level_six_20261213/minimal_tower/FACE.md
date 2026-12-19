# A bound for four types of unconstrained parent

With the hypotheses of [the component test](COMPONENTS.md), including the ordinary three positive parameter Tor groups, a charge-stable ordinary 583 inside the actual origin fibre, and generation by any numbers of unconstrained 1, 32, 320 and 165 superfields, the generic rank of the field quotient is at least

    641 × 65536 = 42,008,576.

The 320 is gamma-traceless. A full vector-spinor is included by adding a 32. The rank counts components of both parities together, not on-shell degrees of freedom. This is a necessary condition, **not** existence at equality. The test uses neither a square kinetic nor a strict unconstrained resolution for the parameter tower.

## A shorter obstruction at the extreme weight

Use doubled weights. Write A for the quotient of the origin fibre by the specified 583, and m for its greatest first weight. The supersymmetry algebra there is the exterior algebra on the spinor. Take the associated graded for its augmentation filtration. Dualizing a homogeneous surjection gives a subspace of the sum of

    Λᵏ Σ* ⊗ Y*       (Y = 1, 32, 320 or 165)

closed under contraction in the exterior variables. This closure is for the entire sum, even when copies mix. All components here are finite, so the spin character is unchanged. One may use only the actual generator types in the head: they are a quotient of the listed generators. In particular a missing Y in A cannot contribute.

Consider a highest vector at first weight m in this dual graded module; B₅ representations are self-dual. Each contraction removing an exterior factor of negative first weight would have weight m+1 and hence vanishes. In the exterior basis this means there are **only positive** factors. The Lie root spaces increasing the first weight kill those factors individually. They must therefore kill the final slot as well. Their common kernel on Y* is exactly its top first-weight space: each transverse highest vector in that kernel is already a full highest vector, and lowering by transverse roots fills the face. The same reasoning works for the transverse constituents of every partial contraction: its remaining exterior factors and last slot are still maximal. Consequently its transverse types, prefixed by the remaining first weight, must occur as actual B₅ highest weights of A, not merely as torus weights.

The transverse group here is Spin(9) in the weight calculation, not an assumption on a wave. Write S for its 16. The possible last slots (first weight r, transverse module L) are

| Y | r | L |
|---|---:|---:|
| 1 | 0 | 1 |
| 32 | 1 | 16 |
| 320 | 3 | 16 |
| 165 | 2 | 36 |

In the last two cases take the top vector times a spinor, or the top vector wedged with a transverse two-form. Thus the highest vector must occur in Λ^(m−r) S ⊗ L. This test is per summand: all contractions are taken in the sum and then projected; a missing spin type maps to zero in every projection.

## Cuts

* At m=14 with a required transverse singlet, none of the four sources can supply it. The needed multiplicities are those of 1,16,16,36 in exterior degrees 14,13,11,12 respectively, all zero. [Weyl alternation](transverse.log) uses the 16 signed weights of S and checks dimensions and exterior duality. Five cases admit a 462 in A; they are here and need no exclusion of that type.
* For m=11 with transverse spinor or m=12 with transverse vector but no singlet, a scalar source cannot contribute: the corresponding multiplicities in exterior degrees 11 and 12 vanish. A spinor source needs exterior degree 10 or 11. Leave one exterior index uncontracted. Its product with the last spinor has transverse constituents 1,9,36,84,126. The 126 is forbidden: at first weight 2 that would be the missing 462. The last two rows of the table show this constraint is injective on the possible highest lines. This step does not assume the 165 is absent.
* At m=12 with required transverse singlet, neither a scalar nor spinor can contribute: degrees 12 and 11 have no 1 and 16 respectively. The other two candidates have a single highest line each. The 65 is absent in A, so no partial contraction at first weight 4 may have a transverse scalar. For the 320 keep one exterior slot and pair it with the final spinor. For the 165 keep two and use the alternating bilinear (x,y) ↦ C(x,Xy) with X in the transverse Lie algebra and C the invariant spinor form. Both tests are injective on the indicated lines.
* At m=11 with required transverse spinor, or m=12 with required transverse vector but no singlet, the 320 is absent. For the 165, leave one exterior argument x and project by (x,X) ↦ Xx. This is the forbidden first-weight-3 transverse spinor. The two tests on the 165 have full rank 3 and 2 respectively.

## Matrix controls

[face.rs](face.rs) tests the four simple raising equations at the desired weight, then the forbidden contractions. The spinor uses four exterior bits with simple raisers twice the adjacent creation-annihilation operators and twice the last creation operator. The adjoint is their Lie algebra, with its action computed by commutators. The invariant bilinear and closure in the operator basis are checked directly. [face_audit.rs](face_audit.rs) instead uses lowest weights, exterior complement, a nine-vector Clifford basis with parity as ninth gamma, and the action on vector two-forms. The primes are 65521 and 32003. [vector.rs](vector.rs) and [vector_audit.rs](vector_audit.rs) specialize the same two methods to the transverse vector.

| degree, final slot, target | columns | raising pivots | additional pivots | independent total |
|---|---:|---:|---:|---:|
| 9,16,1 | 2208 | 2207 | 1 | 2208 |
| 10,36,1 | 3120 | 3119 | 1 | 3120 |
| 9,36,16 | 3118 | 3115 | 3 | 3118 |
| 10,36,9 | 2316 | 2314 | 2 | 2316 |
| 10,16,16 | 1200 | 1198 | 2 | 1200 |
| 11,16,9 | 728 | 727 | 1 | 728 |

The full column ranks alone imply the characteristic-zero exclusions in these six tests. The intermediate modular nullities are not used as lower bounds on rational nullity.

For the spinor source [spin_face.rs](spin_face.rs) identifies the two unfixed slots with End(S), projects onto the symmetric part for the invariant spin metric and subtracts the scalar and vector. Its coefficient is 16 times that projection, a unit at the test prime. In the four-bit model the nine self-adjoint gamma matrices are the eight creation or contraction matrices times parity and parity itself. Their commutators give the transverse algebra. The symmetric dimension is 136=1+9+126. [spin_face_audit.rs](spin_face_audit.rs) uses the other spin basis and tests all 126 independent products of four distinct orthogonal generators, checking symmetry and the full diagonal Gram. These are not just two tests of a shared table. The earlier ++ nine-row shortcut with a scalar added ([singlet](singlet.log), [audit](singlet_audit.log)) works when both the 165 and 462 are absent; it is not used when the 165 is available.

## Enumeration and point of failure

The [first slice](../first_slice/README.md) bounds the enumeration: a Spin(10) weight of first coordinate ≥8 costs at least 660. For smaller first weights, enumerate all allowed dominant weights and group outer mates. The 210s are sorted by doubled weight, so the four-form comes **before** the traceless cubic. Sorting by dimension alone can interchange them. Every survivor of triangular inverse branching in the new intervals is checked by short-root alternation and the dimension identity. The intervals exclude their predecessor at the inventory stage.

| multiplicity dimension | inventories | character candidates | records |
|---|---:|---:|---|
| 0..321 | 116512 | 1 | [previous certificate](COMPONENTS.md) |
| 322..440 | 436332 | 4 | [next](next.log) |
| 441..560 | 1515713 | 31 | [more](more.log) |
| 561..659 | 3315109 | 74 | [third](third.log) |

The [profile through 560](peaks.log) and [third profile](third_profile.log) give the first-weight maxima and relevant multiplicities. Among the 109 new candidates, the cases above remove 44 with a required scalar at 14, 39 with a scalar at 12, 9 with a vector at 12, and 13 with a spinor at 11. [Reconciliation](reconcile.log) checks counts, disjointness, inventory dimensions and the face conditions. In particular, all 96 candidates **below** 641, including the old minimum, are excluded.

Four inventories remain unclassified in this window at dimensions 641,642,652,653. At 641 the surviving character has multiplicity representation 1 + 2·(10 ⊗ (16+conjugate 16)). A has a single 320, a single 65 and no 165. There are two transverse spinors at first weight 11. The scalar and spinor sources cannot supply them. A single 320 head would have to supply **both** by degree 8. The earlier forbidden 65 projection is now legal. [Available lower highest-weight multiplicities](shadow.log) are constraints on the joint image of their contractions, not a realization. This is also why simply continuing the enumeration is insufficient.

## Reproducibility

All programs are standalone Rust, edition 2021, optimized with overflow checks. The three inventory programs need no arguments. The arguments of profile, peaks, third_profile, shadow and extra_metric are respectively 560,560,659,641,4096. The latter is an alternative minimum search for the character with an additional 65, not a parent test. The two finite primes are used for lower bounds only. The receipt check at the project level reads files without running the programs.

## Why the same face cannot exclude 641

At 641 the transverse 16 actually occurs **four** times in Λ⁸S ⊗ S. Choose any two of those copies. For exterior degree j left after contraction, the resulting transverse module is an image of 2·(Λ^(8−j)S ⊗ S) inside ΛʲS ⊗ S. On each type its multiplicity is at most the smaller of the two multiplicities. In all 52 nonempty intersections this upper bound fits the B₅ multiplicity budget at first weight j+3. This uses the same top-weight-3 generator, not two copies of the 320. [Weyl count](capacity.log), [independent folded count](capacity_audit.log). The first method sums a signed orbit against the weight table; the second enumerates subsets and folds each weight after shifting by rho. The latter checks dimension in every degree. The two agree on 52, not the initial handwritten tally of 55.

This gives a partial dual exterior module: take all contractions and their full spin spans. It is closed under contraction by equivariance. Because each partial contraction is killed by the positive first-coordinate root spaces, its full spin span has exactly the corresponding prefixed highest types. Thus these two top copies and their forced descendants alone fit. It does **not** show that the full character is generated, that it lifts polynomially in momentum, or that it carries the required null wave. A useful next test has to couple this piece to the remaining constituents or to momentum-dependent multiplication. Testing more linear combinations solely for this face's upper multiplicity bound cannot decide it.
