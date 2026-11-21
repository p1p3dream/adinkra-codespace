# A complete field lift for the larger quadratic PBW30 target

For the 23,595-dimensional quadratic PBW30 three-form target, adding
momentum-degree-three source data removes the earlier degree-26
mismatch. The 257 and 269 field replays pass **all 255,127 literal anchor
rows each**, including 131,203 three-form and 123,924 metric quotient rows.
That is a modular lift, not a characteristic-zero or off-shell result.

## Frame and scale basis

The degree-three frame root system has 727,628 rows and 167,056
columns. Its characteristic-zero rank is 166,645, by the modular lower
bound and the independent 411-dimensional character bound. The sparse
peeler now preserves pivot data rather than discarding it. It leaves a
12,000-column tail, which the 4090 sketches and eliminates exactly
in the field. The GPU back-solves the dense echelon matrix with bounded
integer products in FP32. Sparse back-substitution restores the omitted
coordinates. A separate replay against every original equation gave
zero residual and checked an identity block for all 411 vectors.
The four degree-three scalar vectors passed the corresponding check.

The same signed root matrix was reduced separately at 257 and 269.
Its reduction at 257 reproduced the previous input bytes. Both field
bases have the same ordered identity rows, so their coordinates can
be compared without an arbitrary change of basis. A synthetic
36-dimensional kernel with isolated and repeated columns passed;
a single-entry mutation generated 234 nonzero original residuals
and was rejected.

## Literal gauge tests

| Lowest PBW band | Literal rows tested | Coefficient and augmented rank at 257 | At 269 |
|---|---:|---:|---:|
| 26 | 17,740 | 164 and 164 | 164 and 164 |
| 24 | 84,303 | 394 and 394 | Not separately extracted |
| 22 | 183,909 | 417 and 417 | 417 and 417 |

Each test uses the 128 earlier covariants and the 415 verified
degree-three field vectors. The augmented kernel at degree 22 gives
a normalized coefficient vector, not just a rank equality. A
separate replay using the weighted source directly checks the complete
literal layout in both fields, including all rows below the fitted block.
Those rows cannot receive any contribution at this source cutoff:
the lowest frame PBW degree is 25, the matter operator lowers it
by at most three, and the metric operator lowers it by at most one.

The next characteristic-zero gate is to reconstruct a source in a
common rational normalization and substitute it into the signed root
equations and every literal output row. Matching field ranks is not
that proof. The 7,865-dimensional family and the independent off-shell
gauge operator are not settled by this result.

The [common Gaussian reconstruction](physical-fk-frozen-flat30-common-gaussian-reconstruction-20261120.md)
fixes a 417-square and verifies both embeddings in that normalization.
The first held-out CRT trial has not yet recovered a rational source.

[Verified bases and literal field checks](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-degree3-field-basis-20261120/).
