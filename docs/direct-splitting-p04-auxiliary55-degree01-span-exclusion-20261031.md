# Frozen-law degree-(0,1) two-form auxiliary span exclusion

This closes one finite auxiliary class, not the 11D off-shell problem.
Let the added bosonic module be any finite free direct sum
`A=(Lambda²V*)^m`, with `m>=1`. Keep the old component laws and old
field-level gauge presentation frozen. Permit every Lorentz-equivariant
constant `X_alpha:F_old -> A` and every momentum-linear
`Y_alpha:A -> F_old`. The prospective fermion-return correction is
`Y_alpha X_beta+Y_beta X_alpha`.

The exact `Spin(11)` character counts give two independent `X`
intertwiners per copy and five independent `Y` intertwiners per
copy. The two `X` channels are the vector wedge with a spinor
one-form bilinear and the contraction of a spinor three-form
bilinear. Six Clifford factor orders `(A,p,u)` have an exact
rank-five minor, so they span all five `Y` channels. The auxiliary
coordinate basis is **dual** `Lambda²V*`; the old vector-spinor
and momentum bases are primal. The exact
[variance canary](../results/direct_splitting_p04_aux55_composition_20261031/variance_canary.json),
SHA-256 `74c7859bdcd5af04803203182cee31518b528416d532eb84432a3cd9a3c84d17`,
checks all 22,528 `X` and 116,160 `Y` basis cases for the boost
`J_01`, plus 6,160 deterministic cases across all 55 Lorentz
generators. Every residual vanishes. The
[independent Hom/variance audit](../results/direct_splitting_p04_aux55_composition_20261031/variance_hom_independent_audit.json),
SHA-256 `38deb0266a3b3bbcde72294e44e572027235bcc694f3f57f2cd3c0b62276df9b`,
checks the Clifford/charge invariance, dual action and multiplicity
counts separately.

The [complete composition screen](../results/direct_splitting_p04_aux55_composition_20261031/receipt.json),
SHA-256 `cc948efec19c2b88a66f6bb9c45a9afb08f1b12b6f33b3a74e6e591ac1c27db3`,
maps all twelve displayed products into the saved complete
37-dimensional degree-one fermion endomorphism basis. Its 1,500
holdout evaluations reconstruct the abstract basis with zero
mismatch. It intersects the 26-dimensional gauge-preserving
subspace, then removes the six gauge-valued maps using their actual
row-reduced gauge coordinates. The resulting candidate span in the
20-coordinate P04 quotient has exact rank **four**. Adding the
frozen defect raises rank to **five**. The separating functional is

```
lambda=(1,1,0,...,0),
lambda(candidate span)=0,
lambda(frozen defect)=-405/16.
```

The [independent direct-span audit](../results/direct_splitting_p04_aux55_composition_20261031/independent_audit.json),
SHA-256 `91f74b6ebf7e9e1416b23c2fb59ba1ca6804e8dd7006d2c40b6fbfbb913099c6`,
rebuilds the exact ambient candidate-plus-gauge rank 14 and the
rank-15 result after adjoining the frozen class. Scripts:
[`composition screen`](../scripts/offshell11/p04_aux55_composition_screen.py),
[`variance canary`](../scripts/offshell11/p04_aux55_variance_canary.py).

A single 55-dimensional copy also fails the pair-00 rank-145
necessary gate by dimension alone. More copies do not evade the
linear-span obstruction: for `A=W^m`, each `X` and `Y` decomposes by
copy and `YX` is a sum of products from the same complete `2 by 5`
single-copy span. Since the frozen P04 class lies outside that span,
**no finite number of free two-form copies** with this degree
assignment and frozen laws can cancel it. Mixed auxiliary irreps,
changed old laws or gauge maps, derivative-dependent `X`, nonfree
constraints, and higher degrees are outside this result. No full
32-charge closure or action is constructed.
