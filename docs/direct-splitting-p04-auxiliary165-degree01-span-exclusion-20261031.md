# Frozen-law degree-(0,1) three-form auxiliary span exclusion

**Scoped result.** The first
boost-covariance canary incorrectly treated the auxiliary three-form
as `Lambda³V` in the displayed coefficient basis. That basis is
`Lambda³V*`. With its dual action, and the old vector-spinor and
momentum in their primal bases, the
[full boost canary](../results/direct_splitting_p04_aux165_composition_20261031/variance_canary.json),
SHA-256 `0485ac94f0c71579b05174b564195e376f811f147a11be8b89b772d1cd8e97ba`,
checks all 22,528 `X` and 348,480 `Y` basis cases for `J_01` with
zero residuals. Another 6,160 samples cover all 55 Lorentz
generators. The wrong primal-auxiliary action fails boosts. The
producer-side variance gate and the full-domain replay are
[independently audited](../results/direct_splitting_p04_aux165_composition_20261031/variance_hom_independent_audit.json),
SHA-256 `649568a41cb662ab3d548a046467794556bf9e16b0740922d10fdb8612ec82bb`.
That audit verifies the dual action, gamma/charge invariance, and
the complete two-by-five Hom inventory.

This is a bounded negative result for **one** auxiliary architecture,
not an obstruction to off-shell 11D supergravity in general.

Let the extra bosonic fiber be one free `Spin(10,1)` three-form
`A=Lambda³V*`, dimension 165, metric-isomorphic to `Lambda³V`.
Keep the old `175|320` component
transformations and their field-level gauge presentation frozen.
Allow a constant supercharge map `X_alpha:F_old -> A` and a
momentum-linear return map `Y_alpha:A -> F_old`; the proposed fermion
closure correction has the form

```
Y_alpha X_beta + Y_beta X_alpha.
```

This degree assignment escapes the earlier fixed-boson-law
**constant return-map** no-go. The different strict three-form
superfield-parent no-head theorem also does not apply to this
auxiliary role.

The exact `Spin(11)` character counts give two `X` intertwiners and
five `Y` intertwiners. `X` is spanned by a vector wedge with the
spinor two-form bilinear and a contraction with the spinor four-form
bilinear. Six orders of the three Clifford factors `(A,p,u)` have an
exact rank-five evaluation minor, so they span the entire return Hom
space. The pinned internal metric/charge coordinate branch uses the
input-vector metric on the wedge channel, not on the four-form
contraction channel; the return map uses the output-vector and
auxiliary-form metric factors, without a second charge-form metric
insertion. This branch reconstructs the complete P04 abstract
intertwiner coordinates on 1,500 independent holdout evaluations.
Other tested sign branches fail explicit holdouts and are not used.

The [exact composition screen](../results/direct_splitting_p04_aux165_composition_20261031/receipt.json),
SHA-256 `b8b8fcbe6268face5de1a1c925d944e1bf578f27e5b60bfa4991ea639e405214`,
maps all twelve displayed `X/Y` products into the certified
37-dimensional degree-one fermion endomorphism Hom space. It solves
for combinations lying in the 26-dimensional gauge-preserving
subspace, then removes the six gauge-valued maps using the **full
gauge-row reduction**, not merely by dropping pivot coordinates.
The candidate intersection has dimension eight before quotienting;
its image in the 20-coordinate P04 quotient has rank **four**.
Appending the frozen Euler-dependent defect raises the exact rank to
**five**. A compact separating functional is

```
lambda = (1,1,0,...,0) on the 20 quotient coordinates,
lambda(candidate span)=0,
lambda(frozen defect)=-405/16.
```

The [independent direct-span audit](../results/direct_splitting_p04_aux165_composition_20261031/independent_audit.json),
SHA-256 `fc386384c296b45f7798526ff6e2418c60dc78d41d43d6a5f15da65a524774ce`,
rebuilds the candidate, gauge, and frozen coordinate spans from the
saved group data. At three primes the candidate plus gauge span has
rank 14, while appending the frozen representative has rank 15.
The producer script is
[`p04_aux165_composition_screen.py`](../scripts/offshell11/p04_aux165_composition_screen.py).

Therefore **no linear combination** of the complete displayed degree-(0,1)
three-form coordinate compositions cancels the frozen defect in this
gauge-preserving quotient. A consistent bilinear factorization would
lie in that linear span, so the specified Lorentz-equivariant family
is excluded. The original primal-auxiliary boost failure is
superseded, not hidden.
This result does
not exclude multiple auxiliary irreps, derivative-dependent
`X`, changed old-old transformations, nonfree/constrained
auxiliaries, a different gauge presentation, or higher degrees.
The complete 32-charge, bosonic, mixed, action, and physical-null
tests remain open.
