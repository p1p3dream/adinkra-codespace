# Full generic little group: reduction to the spinorial gate

The [transverse result](README.md) chooses different scales on the two reflection halves. To demand the mixed rotations as well, use the actual two-dimensional generic comparison space in the [opposite Ward construction](../../../p05_117_kinetic_test_20261209/generic/README.md). In the reference frame the form on multiplicity has twisted invariance under the diagram reflection θ negating the mixed generators. The multiplicity involution R implements θ, so simultaneous R on both arguments normalizes the form space and exchanges the two one-dimensional geometric sheet forms. The invariant line is the sum of one sheet form with its R transport. This sum is nondegenerate since the two forms are supported on disjoint sheets. It is diagonal by reflection halves, and nondegenerate on each. The unique transverse 128 in M₋ is orthogonal to its 432 and has nonzero induced scalar relative to the pointed metric. Normalize the invariant line by this scalar, so the marked coefficient before phase and active metric is 128.

Averaging an integral comparison with its R transform preserves integrality and the marked residue, as both marks have sign minus. On opposite arguments R is transported by g. Thus there is no need to test the anti-invariant line for a nonzero physical residue. The even line has a constant representative B in the reference model. Its pullback descends by count parity; an allowed scaling for a regular **nonzero** marked residue has to be t⁸ times a DVR unit. Indeed the marked product has exponent −8 and the pointed coefficient is a unit. This identifies the physical line without assuming that its other entries are regular.

## Exactly one remaining possible pole

Let Z in Y ⊗ M₊ be the reference space with both entire native count-one and count-three projections zero, with active corner removed. It is precisely the space of admissible −5 coefficients on that block. Necessity follows from count scaling, and sufficiency from t⁻⁵ T_t z itself: it is integral in the raw ideal equations by odd parity and vanishing below five, belongs to the generic selected space, and hence belongs to the saturated cap. The half has F=S. Conversely no coefficient below −5 is possible by the [floor argument](README.md).

By block orthogonality the only permitted negative exponent for t⁸ B on S × F is −2, i.e. δ⁻¹, from pairing two such −5 coefficients. Consequently the integral full-stabilizer reciprocal comparison with nonzero physical residue exists **if and only if**

    B restricted to Z × Z is identically zero

with the nondegenerate active factor suppressed. Do not replace total isotropy by Z=0 without further proof. In particular a nonzero vector in a kernel need not be a nonzero pairing obstruction.

## The right size for a native test

Z is Spin(9)-stable. Its ambient representation is (44+84) ⊗ (128+432). It has dimension 71680 but has *zero* ordinary GL4 invariants. Use the double cover of the paired GL4 and the characters det^(±1/2). In doubled weights they are ±(1,1,1,1). The [character calculation](semi.log) gives 13 distinct Spin(9) types and 38 copies. Each sign has a 38-dimensional test space. This is not the old rank-49 bank.

Each spinorial highest weight is the sum of the spinor highest weight and a tensorial dominant weight. The latter has a GL4 fixed vector by the [exterior Cartan product argument](../gl4/README.md); the spinor has both determinant half-lines. The Cartan product of nonzero vectors is nonzero (multiply highest-weight matrix coefficients on the connected group). Each constituent therefore has at least one such line of each sign. Equality in the total count makes the lines unique. Since the constituent is self-dual, its invariant metric pairs the two lines perfectly. By complete reducibility the total-isotropy test is exactly the pairing between the two corresponding **kernels**. The negative half can also be generated from the positive one by a compact Weyl lift inverting the four torus weights and normalizing GL4.

A rank-38 lower bound from authenticated native rows on one sign would suffice for a positive comparison decision. Anything less requires the actual kernel or another certificate; sampled zeros do not suffice. The present calculations give the reference-space inventory and pole reduction, **not** that rank or a full-stabilizer residue verdict. The marked generic form is normalized using the selected coevaluation, not a replacement for the missing native spinorial rows.
