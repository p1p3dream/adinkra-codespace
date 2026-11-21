# Three-form and gravitino bridge into the constrained rank-120 image

**Updated status:** the two saved theta16 `00100` highest seeds have
now been joined to exact source maps. Their ambient `Fhat120` gauge
Ward vanishes and their transverse images are independent. See
`actual-image-a3-ambient-ward-positive-20261031.md`. The constrained
source membership and gravitino map remain open. The audit below
records the starting gate, not the final three-form result.

## Status of saved maps

The trace-inclusive metric lift is a genuine map into
`I_sigma = Fhat120(C_sigma)` with a global metric gauge Ward identity.
No corresponding map from the old three-form or old vector-spinor field
presentation to `I_sigma` is certified in the saved rank-120 work. The
rank-120 preflight explicitly lists both as missing. Later trace-lift
work supplies the metric map, not the two missing field maps.

Several nearby results do not fill this gap:

- The leading three-form representative in
  `adynkra-11d-threeform-source-representative-20260913.md` belongs to the
  Cederwall pure-spinor comparison. Its higher-momentum representative is
  unexpanded and it is not an `Fhat120(C_sigma)` map.
- The `scalar_gravitino_polynomial_lift_v1` receipt constructs a first
  descendant into a 1408 parameter with a gauge witness modulo `p^2`.
  It does not identify the old gravitino with the rank-120 image.
- The `1408` three-/four-form positive coupling is a target-space
  compatibility identity. Its note explicitly leaves the scalar-source
  join open.
- The actual constrained-source 560 and 45 extraction witnesses are
  descendants of the metric source. They are not independent old-field
  gauge-descending three-form and gravitino maps.

Accordingly there is no saved exact generic-nonnull rank or gauge-descent
receipt for either old field into `I_sigma`. The metric rank-55 result
cannot be promoted to retention of the full old `175|320` presentation.

## Smallest bounded source test

Use the same conventional source grading as the metric lift. The validated
ordinary-scalar inventory has two `00100` three-form copies at theta16.
It has two `00001` spinor copies and one `10001` gamma-traceless
vector-spinor copy at theta17. Thus the undressed Lorentz-equivariant
source-lift ansatz has only two coefficients for `A in Lambda^3 V`, and
three for `psi in V tensor S`. These counts are not maps into the image.

At generic nonnull `p=e0`, the old three-form gauge image
`p wedge Lambda^2 V` has rank 45 in the 165-dimensional field, leaving
`Lambda^3 V10` of dimension 120. The old gravitino gauge image
`p tensor S32` has rank 32 in the 352-dimensional field, leaving a
320-dimensional quotient. These ranks are exact coordinate-injection
facts, independently rechecked in
`actual-image-a3-psi-source-gate.json`. They are generic-nonnull ranks,
not null physical dimensions `84|128`.

For each sign branch, construct the literal two theta16 three-form
embeddings `J_A^(1,2)` and three theta17 vector-spinor embeddings
`J_psi^(1,2,3)`, with normalization tied to the bound scalar fixture.
The first decisive calculation is the coefficientwise kernel of

```
Fhat120 sum_i a_i J_A^i(p wedge lambda2),
Fhat120 sum_j b_j J_psi^j(p tensor epsilon).
```

Test the full 55-dimensional two-form parameter and 32-dimensional
spinor parameter, not a single polarization. Because the maps are
Lorentz-equivariant polynomial operators, an exact identity at one
nonnull orbit representative extends to the dense nonnull locus only
after its momentum homogeneity and Lorentz covariance are certified.
The preferred certificate is a coefficientwise identity, as for the
metric lift. If both coefficient kernels are zero, the undressed family
stops. This excludes only the specified theta16/theta17 family, not
momentum-dressed lifts.

For every surviving coefficient vector, impose `M_sigma J=0` and
`N_old J=0`, or construct an explicitly bounded polynomial correction
that makes both identities hold. Then calculate image ranks on all
120 transverse three-form and 320 transverse vector-spinor quotient
coordinates at `p=e0`. A nonzero three-form map to an irreducible
Spin10 120 channel could prove rank 120 if its target grade and
equivariance are independently established; nonzero on one coordinate
alone does not certify the full rank or source membership. For the
fermion, compute the full quotient rank rather than identifying the
Lorentz gamma-traceless 320 with the momentum-dependent gauge quotient.

Finally compare the two maps and the metric map against the old
supercharge transformations and the P04 20-coordinate defect. Even
passing all generic-nonnull ranks does not settle the intrinsic
generic-null physical socle. The unchanged transverse-44 orbit is
already excluded there; any physical comparison must use the new
primitive socle preimage and an explicit map of intrinsic image fibers.

## Exact scope

The accompanying receipt is a cheap exact inventory and gauge-size gate.
No rank-120 target action was run, no GPU job was launched, and no
three-form or gravitino retention claim is made.
