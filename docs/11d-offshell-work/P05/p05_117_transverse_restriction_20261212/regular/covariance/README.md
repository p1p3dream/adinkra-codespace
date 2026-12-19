# How few inherited rotations suffice to force the full 117?

**Decision.** Keep all 32 charges and the [specific triality Spin(7)](../spin7/README.md). Allow new rotations for every other direction. Require a regular transverse Spin(9) implementation and an extension to the connected generic little Lie algebra over the original pinned fraction field K. Among wave-bearing saturated matched charge subquotients of the actual single117 carrier U, **only the full size is possible**: 1,120 copies, rank 73,400,320 per term. The generic joint representation is then irreducible over K. We do not assume irreducibility to get the size bound.

This is stronger than testing inherited Spin(8), but it is not a no-go result for all replacement actions. With no retained rotation at all there is exactly one smaller geometrically conjugate pair left as a candidate for generic joint simplicity: two 144s, rank 18,874,368 per term and geometric 4C₂ = 85. Its existence on the actual matched lattices is **not established**. It is not the previously tested original 85 eigenspace.

## Contract

Work on the [original pinned family](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md), K = Frac(Q[[δ]]). Form nested generic charge subspaces, take saturated matched intersections in both U terms and pass to the quotient. Require a nonzero original wave in that subquotient. Its equation cokernel W is then the active 256 killed by δ, by the [matched flag comparison](../../../p05_full32_cartan_plus_factor_filter-20261204.md). Rotations act on the charges as prescribed, preserve the grading and intertwine D on the matched terms. The transverse Lie algebra B4 fixes δ and must act regularly. Generic D5 denotes the little algebra after splitting; the generic extension itself is required over K, but its mixed generators need not be regular at null.

The retained B3 is the stabilizer of the nonisotropic half-spinor e₀ + e₁₅ in the Spin(8) fixing the ninth transverse axis. The two subspaces defining the subquotient must be stable for this B3, and the new action there must agree with the inherited one, or be isomorphic as a joint charge and B3 module. The argument needs only an upper bound of two B3 singlets in the **multiplicity after charge removal**. Matching only the special physical 256 is not this hypothesis.

## 1. A regular parity rules out the 44 and 84 escape routes

After active removal the radical charge simple is X + Y, with X the spinorial 128 and Y the tensorial 44 + 84. The involution Γ of the [ambient splitting](../ambient/README.md) is + on X, - on Y. It is regular on the original equation lattice by the corrected transverse center. Generically it belongs to the charge algebra, hence preserves every charge subspace, without rotation stability. Consequently it preserves the saturated equation intersections and descends integrally through the subquotient. It is + on W by naturality: the numerator cokernel injects into the original one, and the new cokernel is its quotient. In particular Γ preserves the image of the new equation and transfers to the field term.

Even a **new** transverse action commutes with Γ: the reference label implementer is an even radical bivector plus the active implementer, and all remaining multiplicity operators commute with the charges. The generic equality holds on the free terms. Remove the regular active factor equivariantly. The remaining cokernel is a trivial line for the semisimple transverse algebra. It is a quotient of the Γ-positive part of the regular equation term. That part must contain a generic singlet: the polynomial in the transverse Casimir projecting to eigenvalue zero has unit constant denominators in residue characteristic zero, is integral and acts as identity on the line. The generic Γ-positive part is **X tensor M**, not the whole radical simple tensor M. Therefore the new multiplicity M contains X* = 128. This argument does not use an inherited action on the numerator except to establish regularity of the original Γ.

This is a necessary condition on every wave-bearing matched charge subquotient of U even without the B3 hypothesis. In particular the [32-copy generic re-completion](../extension/README.md) cannot evade it. Arbitrary unrelated lattices are not covered.

## 2. Generic descent leaves just two possible pairs

The generic Clifford action is [split](../../garden/README.md). Subtracting its canonical infinitesimal spin implementer leaves a representation on M, of dimension at most 1,120. To contain the doubled B4 weight (3,1,1,1), D5 interlacing forces a constituent of doubled weight

    (a,b,1,1,±1),   a odd ≥ 3,   b = 1 or 3.

Both signs occur equally: K(√(-δ)) exchanges the spin nodes, as in the [generic descent check](../extension/AUDIT.md). At fixed b the Weyl dimension increases with a since only the first Dynkin coefficient increases. Thus the first two possible values suffice:

| a,b | dimension per sign | conjugate cost | 4C₂ |
| --- | ---: | ---: | ---: |
| 3,1 | 144 | 288 | 85 |
| 3,3 | 560 | 1,120 | 117 |
| 5,1 | 720 | 1,440 | 133 |
| 5,3 | 3,696 | 7,392 | 165 |

For a simple K multiplicity there is just one conjugate pair, not several copies. Indeed over the quadratic field the algebra splits, with a split form of each highest-weight module. Restrict scalars of one of them to K. It becomes exactly the two inequivalent conjugates on extension, so is K-simple. If a K-simple module contained that weight, the intertwiner space from this restriction of scalars would be nonzero after extension, hence already nonzero over K by linear equations. Simplicity makes it an isomorphism. This avoids assuming an unspecified Schur index. For reducible M, at least one of the two affordable pairs must occur.

## 3. The retained spinor stabilizer eliminates the smaller pair

For the chosen B3 the matching half-spin eight of D4 restricts to 1 + 7, the vector eight and other half-spin eight each to the irreducible 8. Each geometric D5 half-spinor therefore has B3 character S = 1 + 7 + 8, while the ten-vector has V = 2·1 + 8. The gamma-traceless vector-spinor has class (V - 1)S, and the gamma-traceless two-form spinor has class (Λ²V - V)S. The gamma traces and the corresponding D4 branching are detailed in the [extension audit](../extension/AUDIT.md).

By Λ²8 = 7 + 21, the classes S, VS, (Λ²V)S have 1, 3, 4 fixed directions respectively. Thus **each 144 needs two, each 560 has one**. On the original U the inherited multiplicity contains only two fixed directions. Semisimplicity ensures a subquotient cannot increase this number. The 85 pair needs four, before adding any other summands. It is impossible. The 117 pair consumes the entire available dimension, so there is no room for additional types or a proper cut.

In particular the only possible subquotient is U itself. A charge-invariant generic subspace must have the whole Clifford simple times a multiplicity subspace. After extending to the quadratic field the two 560s are simple, distinct and occur once. A joint invariant space over K must descend a sum of them, and descent interchanges them, leaving zero and the whole space only. This proves generic joint **irreducibility over K**, not absolute simplicity or uniqueness of a choice of operators. The original action attains the bound.

## Limits

The vector-stabilizer Spin(7) is different; the same singlet count there gives zero for both candidates. If the triality subgroup is also reassigned, the comparison to the parent's two singlets is lost. See [checks and remaining gate](AUDIT.md). No statement is made about strict off-shell closure or a global action. The 256 nonzero-null waves, ordinary origin dimension 583 and matched-image defect 329273 are distinct. The ordinary +2 and raw -4 conventions have not been changed.
