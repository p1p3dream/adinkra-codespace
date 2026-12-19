# On the pure-outer drop line the shared metric vanishes on both fixed slots

Use the ambient basis of the [exact cut atlas](p05_doublet_carrier_rank4_pure_outer_core_cut_atlas-20261202.md). At every point of its difference-drop line the hyperplane covector has first two entries zero. Both particular outer lifts e0 and e1 therefore belong to the visible hyperplane, even at the two points with larger common kernel and on the second TN chart. This is a constraint on the metric restricted to their span, not on the rank of the full metric.

Restrict the three channel copies to these two rows. On each tensor side the literal augmented mismatch kernel on these six coordinates has dimension three. Let A be the two-by-two restriction of the shared Hermitian inverse metric divided by four, with row-major entries a,b,c,d. On each three-dimensional kernel compress diag(A,2A,A) minus that side's fixed baseline Gram. All two-minors must vanish by the original rank-one conditions. Over the Gaussian rationals, adjoining the real graph coordinate u and its defining polynomial, the reduced Gröbner bases, apart from the defining polynomial, are:

| Graph factor | Remaining basis |
|---|---|
| Irreducible quadratic (both real roots) | a, b², bc, c², d |
| Either rational root | a, bc, d |

In the rational cases c is the complex conjugate of b, so bc=0 implies b=c=0. Thus the whole restriction A vanishes in every case. Each baseline compression has exact rank one. Its two-dimensional radical must annihilate the entire restricted core on that side: a rank-at-most-one Hermitian form nonzero on a subspace has precisely this property by rank-one factorization. These linear conditions on the remaining common metric do not use radicals of the *difference*.

The two fixed slots form a totally isotropic plane for any feasible nonsingular four-dimensional Hermitian inverse metric. The pairing between that plane and a complementary two-plane must be invertible (otherwise a nonzero fixed-slot row is globally radical), and the inertia must be (2,2). This excludes the other signature on the drop line, but not every metric. The off-line exceptional metric loci are outside scope.

[Exact checker](../../../scripts/offshell11/p05_six_rank_four_drop_line_fixed_slots.py) · [Field and rank receipt](six-rank-four-drop-line-fixed-slots-20261202.json).
