# What changes when the selected 117 is tested with transverse rotations only?

**Decision.** For the actual gauge-reduced generic plus carrier U over the pinned characteristic-zero fraction field K, the restriction to the 32 charges and transverse Spin(9) is **reducible**. A proper graded invariant subspace of dimension 8,388,608 carries the entire nonzero-null wave after taking its own matched intersections. It is itself absolutely simple for these *joint* restricted symmetries. It is neither invariant under the full generic little group nor a solution of the global 11D problem.

## Actual inputs and action

Use the [single117 witness](../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md), not v117, an isotypic sum or an abstract copy. Work on its pinned normal DVR R, uniformizer δ, K=Frac(R). Write E,S for the matched free field and equation modules, D:E→S for the equation, and z for the archived active-Morita scalar. Its active restoration is a full 256-dimensional factor A times z. The archived integral field is δz modulo genuine gauge, not an assertion that z is integral. We use the archive's nonzero wave and elementary divisors as hypotheses; we do not evaluate any new field rows.

The transverse H=Spin(9) fixes the pinned two-plane pointwise. Use the [actual charge implementers](../p05_full32_cartan_plus_factor_filter-20261204.md) and [compact reduction](../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md). Over a splitting field the generic module is
    A ⊗ Rq ⊗ (M+ ⊕ M-).
Rq is the 256-dimensional Clifford simple for the second 16 labels at nonzero δ. The two 560s M± are multiplicities for the *full* Clifford algebra. In particular z is invariant under the residual action on Rq ⊗ (M+ ⊕ M-) after subtracting only the active implementer. It need not be invariant in M alone. This distinction is essential.

## The smaller space

Define V over K as the span of all charge words applied to A ⊗ z. This uses the given charge actions, not a choice of one conjugate 560. Charge covariance and H-stability of the generating space imply H-stability. Grading is preserved because the generating space is graded and charge words are homogeneous. Word spans commute with scalar extension.

In doubled orthogonal coordinates each (3,3,1,1,±1) of D5 restricts by interlacing to (3,1,1,1) and (3,3,1,1), once each. Thus M± restrict to 128+432, whereas Rq restricts to 44+84+128. View z as a map
    Z : Rq* → M+ ⊕ M-.
It is a nonzero H-intertwiner. Only the 128 can contribute, and it occurs **once in the domain**. Consequently the image is one simple 128, a graph in the two copies, not their direct sum. Nonzero projection to both follows from conjugacy, but even one would suffice for this dimension. No relative sheet normalization is needed.

At generic momentum the charges generate End(A ⊗ Rq) on the first two factors. Acting by matrix units gives exactly
    V = (A ⊗ Rq) ⊗ im Z,
of dimension 65,536 × 128 = 8,388,608 inside 73,400,320. This equality is after splitting; the dimension descends because V was defined over K. Every charge-stable subspace after splitting is the full first factor times a multiplicity subspace. H-stability of the latter and simplicity of im Z prove absolute joint simplicity of V in this restricted category. The generic parity ranks are equal by any invertible odd charge. The smaller space is not simple for the charges alone after splitting.

## The physical test on matched intersections

Set E'=E∩V and S'=S∩D_K(V). Both inclusions are saturated, hence split as R-modules, with no equivariant splitting presumed. Regular charges preserve the intersections by the archived signed chain relation. For s in S', δD_K^{-1}s lies in E by the original elementary divisors and in V by construction. Hence δS'⊂D(E'). In particular only unit and simple normal factors occur. The special kernel of D' injects into the original kernel by saturation. It contains the archived nonzero δz class with active factor restored: its equation lies in δS and in D_K(V), hence in δS'. The active algebra generates all 256 wave states. Thus D' has 256 simple normal factors and 8,388,352 units. The quotient pair has invertible differential, not necessarily an invariant complement in the integral presentation.

## Limit imposed by the missing rotations

The full generic Spin(10) action cannot preserve V: a 128 in this multiplicity is not a sum of 560 sheets. Even an alternative compatible full little-group action on this exact charge module extending the fixed H action would require a D5 multiplicity restricting to just the B4 type (3,1,1,1). There is no such module: a singleton interlacing set forces λ1=λ2=λ3=λ4=|λ5|, giving equal B4 coordinates. Equivalently, adding all missing rotations in the original representation generates U by its joint simplicity over K. The smaller object depends on the transverse choice. Its existence does not refute the original joint theorem.

For a worldline Garden test over a normalized generic charge frame, the two parity blocks of the Clifford identity give both Garden identities. This is a necessary algebraic check, not a construction of local signed-permutation component fields. A charge-only test cannot select the full 117 carrier over this restriction. No claim here identifies the order-32 nodes, produces a Lorentz-global lift, or assigns the origin spectrum. The matched-image defect 329273, ordinary origin 583 and nonzero-null 256 are distinct.

See [independent verification](AUDIT.md) and [marked pairing consequence](marked.md). Run sh check.sh in this directory; it reads archived bytes and runs only the two small representation controls.
