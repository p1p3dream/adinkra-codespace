# A single nonzero wave forces the entire transverse 117 charge span

**Decision on the pinned family.** Let V be the [transverse word span of single117](../../README.md), not the full 117 isotype or the generic 73,400,320-dimensional little-group module. Let E' → S' be its actual saturated matched field and equation lattices over the characteristic-zero normal DVR, with fraction field K. For **all 32 charges alone**, every proper generic charge subspace, with its own matched intersections, has invertible equation over the DVR. None carries even one nonzero ordinary null wave. This includes subspaces depending on the normal parameter. We do not impose rotation invariance on the proposed subspace.

Thus the rank-8,388,608 transverse pair is **wave-minimal**. It remains [reducible](../../garden/README.md) as a generic charge representation and [indecomposable](../README.md) as a regular matched pair. These are different statements. There are 128 generic copies of the charge simple. The theorem concerns subobjects, not quotients: removing a proper saturated matched subpair by taking a quotient can retain the wave. Nor does it decide other embeddings outside V.

## 1. The intrinsic low-count map

Use the signed [Clifford orbit](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/CLIFFORD-CLOSURE.md), the [count filtration](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md), and the [ordinary detector](../../../p05_117_selected_two_column_null_exclusion_20261208.md). In the active Morita corner at reference δ=1 the odd-count orbit is X tensor N. Here X is the 128-dimensional radical chirality on even Fock masks, N is the single matched 128 graph, and the actual seed v identifies X* with N. In particular the map A ↦ (A tensor 1)v identifies End(X) with the odd-count orbit.

Define L(A) = pr_3((A tensor 1)v) **as an entire raw count-three vector**, not its evaluation at the saved point. The kernel Z is a Spin(9)-subrepresentation of End(X) for conjugation:
- Transverse rotations preserve the radical/active splitting, hence the number of radical theta and lambda variables. Subtracting the active spin implementer also preserves this grading because the active charges do. The count grading respects the homogeneous raw relations.
- The corrected transverse action fixes v and induces the spin action on the radical charge factor; the matched tensor then turns the action into conjugation.

I belongs to Z because the seed starts at count five. We show Z is exactly the scalar line. In particular, **only the global kernel is rotated**, never the kernel of a finite set of point evaluations.

## 2. Detecting every invariant direction

Work after scalar extension to a split field. Use the embedded GL4 algebra for the four paired transverse directions. The authenticated 22 matrices in basis.bin span End(X)^GL4. The 21 signed count-three rows in the prior bank have rank 11 at the test primes. They are necessary conditions on Z, not a definition of Z.

For any A in Z fixed by GL4, form two new matrices by nested commutators with transverse spin operators J_ab lifting Γ_a Γ_b, then projecting to GL4 invariants:

    P [J_23,[J_78,A]],    P [J_20,[J_70,A]].

Each is still in Z. Here P is the invariant projection, computed using the Gram matrix tr(B_i B_j) on the signed bank. Indeed trace is invariant, the Gram is invertible, and every nontrivial isotype is orthogonal to invariants. Exactness for reductive groups in characteristic zero makes P preserve every stable subspace. The primes are used for nonzero minors only, not to assume semisimplicity in positive characteristic. The overall factor four in the spin lift is verified by its commutators with the sixteen radical labels.

The same necessary rows on these two outputs raise the combined rank to 21 at both 65521 and 65537 (roots.log). A separate integer construction without projection gives [direct minors](AUDIT.md). This proves a characteristic-zero lower bound of 21; the actual seed gives the upper bound. Therefore Z^GL4 consists exactly of scalars.

## 3. Why dropping all rotation requirements is legitimate

Every irreducible Spin(9) type in End(X) is a tensor type: its highest weight in ordinary orthogonal coordinates has integral entries since spinor weights subtract. Every such type has a GL4-fixed vector. Here is a proof.

Write the transverse vector representation as 1 + F + F*, with F of dimension four. Let e span the first line and ω be the canonical sum of paired wedges in F wedge F*. In exterior powers 1,2,3,4 respectively the nonzero fixed vectors are e, ω, e wedge ω, ω wedge ω. These four irreducible exterior powers have highest weights (1,0,0,0), (1,1,0,0), (1,1,1,0), (1,1,1,1). Sums with nonnegative coefficients exhaust the integral dominant weights. The Cartan product of nonzero fixed vectors is nonzero: for each vector its matrix coefficient against a highest-weight dual vector is not identically zero on the connected complex group, since its orbit spans. Their product is nonzero on the intersection of the associated dense opens and pairs with the tensor of the dual highest vectors, detecting the highest-weight summand. The projection is equivariant, hence the resulting vector is fixed. This also works for the Lie algebra or its connected lift.

Consequently every nonzero nontrivial summand of Z would contribute a nonscalar GL4 invariant, contrary to step 2. Even a diagonal copy inside a repeated type would do so. Thus **Z = k I**, and the global count-three map has rank 16,383 in characteristic zero. Only the kernel of the ambient map needs transverse symmetry, not any candidate subpair. See character.log for the exact weight check.

## 4. A moving multiplicity space cannot evade the test

Write δ=t² and, if necessary, pass to the complete split Laurent field. These extensions do not change the generic dimensions. In the T_t count frame a generic charge-stable equation subspace is the full simple charge factor times a multiplicity space N'(t) inside N over this field. This uses the generic Clifford matrix units; it does not assume N'(t) has a constant basis. In the active corner its odd-count part lies in X tensor N'(t): the odd seed generates the even radical word sector and odd radical words produce the opposite raw parity. Thus the sector projection acts on the radical factor alone inside V.

Suppose the matched subpair has a nonzero ordinary image. Use the active matrix units to take an integral equation representative with a nonzero read in the chosen active corner. The active algebra is regular and preserves count. Take the odd-count part, which preserves integrality and the read. In the reference frame it has the form

    T_t sum_n t^n (A_n tensor 1)v.

We do **not** suppose that each A_n has image in a fixed proper space. Instead, integrality implies L(A_n)=0 for every n < -3 by looking at each power in count three. All these matrices are scalar by step 3. For n < -5 the count-five coefficient must vanish as well, so A_n=0 because pr_5 v is nonzero. The ordinary read sees only count five at order zero, forcing A_{-5}=c I with c nonzero. Hence

    t^5 sum_n t^n A_n = c I + O(t).

Its determinant has nonzero constant term c^128. The **whole Laurent tensor**, not merely one coefficient, therefore has full multiplicity support, forcing N'(t)=N. No averaging of the candidate subspace or choice of momentum-independent complement was used.

Finally, the matched subpair cokernel injects into the parent cokernel: for a boundary in the intersection the unique generic preimage must lie in the corresponding field intersection. The parent cokernel is identified with the ordinary count-five active 256 and killed by δ. Thus a proper subpair has zero cokernel and, by generic injectivity, invertible differential. The field version follows too: if a field lift has a nonzero special kernel class, divide its equation by δ inside the saturated equation intersection. An integral preimage of that divided equation would make the original field divisible by δ. So every such field lift is generically cyclic for the charges in V.

## Scope

This uses the archived matched embeddings and detector. The ordinary +2 and raw -4 conventions are unchanged. The 256 states are nonzero-null; neither the 583 ordinary origin dimension nor the matched-image defect 329273 is a count here. This does not establish strict off-shell closure, polynomial locality in eleven momenta, a global action, or minimality among all presentations.
