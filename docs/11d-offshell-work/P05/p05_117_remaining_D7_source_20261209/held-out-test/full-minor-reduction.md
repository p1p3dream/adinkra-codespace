# Full minor and reduction check

In the original column order `(O_0,...,O_12,C14,C15)`, use rows `(R_0,...,R_12,s,t)`. Let `a` be the frozen additive C14 coefficients and `b` the frozen subtractive C15 coefficients, both in the original old basis. The replacements `h=C14+Oa` and `g=C15-Ob` have determinant one as a column operation. Both new columns vanish in the first 13 rows, by their retained admissions. The old monic basis change is unit triangular and has determinant one. Hence the 15-row determinant is exactly

```
det(A) * det([[h(s),g(s)],[h(t),g(t)]])
  = 61590 * (841*g(t) - h(t)*g(s)) mod 65521.
```

No additional half-trace, normalization, or witness-determinant factor appears. The normalized combined stencil may be evaluated as a single affine dot; its two constituent g scalars need not be separately read. Row reversal reverses the sign.

## Characteristic-zero scope

Use the local Gaussian rational model at the split prime `(65521, i-24297)`, with `c=-i` reducing to 41224. The check tests the root relation and the invertibility of the listed source-denominator sample modulo 65521, including the 112 and 192 projector divisors, the signed n-leg 7, and the packet divisors 84, 1811939328, and 16384. Powers of these divisors, factorials through 6, and nonzero differences of the interpolation points 1 through 5 introduce no factor 65521. This arithmetic test is not a complete replay of the integral lineage of every deposited residue.

If the archived characteristic-zero operators, reference frame and normalized Laurent coefficient evaluations are taken in their common local model, reducing the original matrix commutes with determinant. For a Laurent expression, this applies to coefficient extraction once the required inverses have unit leading coefficients in the local model; it is not justified by just substituting at a pole. Row or column clearing by local units preserves the nonzero test, whereas clearing by a nonunit does not. Field-derived adjustment weights and monic-basis coefficients need not be characteristic-zero solutions of the elimination equations: one may lift the field weights entrywise, and the column additions preserve the determinant regardless. Only the original input matrix and the common functional normalization need compatible reduction.

Thus a nonzero reduced minor forces characteristic-zero rank at least 15 for these necessary pole conditions on the selected span, provided that integral-model compatibility holds. A zero reduced minor is inconclusive in characteristic zero. Neither outcome alone gives a rank statement on untested source directions, a sufficient regularity criterion, or a kinetic construction.

## Replay

From this D7 directory:

```sh
cargo run --release --manifest-path prefix-proof-tools/Cargo.toml --bin full_minor_check -- .
# Optional suffix after the joint audit is admitted:
# . /path/to/joint-audit.json <authenticated SHA256>
```

The tool pins the retained releases and historic h(s), recomputes the monic-to-original weights and pivot product, and runs direct 15-by-15 Gaussian elimination with row-reversal, zero and nonzero controls. The control matrices are synthetic completions with the actual pivot diagonal and basis change; they do not reconstruct unavailable original old entries or split the measured joint scalar into individual physical g(s), g(t) values. If supplied, the admitted joint value determines the actual minor through the block identity above. No native seed is opened.

The final admission has now been supplied. The [actual second algebra check](independent-minor.json) reports D = 63827 and determinant 41493. An additional [exact denominator scan](seed-denominator-audit.json) reads every one of the 216712 rational seed entries without converting to floating point. The four distinct denominator residues are 113, 47402, 49225 and 45826, all units. This removes a possible bad-prime issue in the seed; it is not a proof about operators supplied by separate archives.

### What needs to lift, and what does not

Let V be the characteristic-zero 15-dimensional space of odd order-one coefficients and L the fifteen necessary pole functionals. It suffices to exhibit **any** fifteen elements of V, integral in the common local frame, whose L-values reduce to the columns used in this determinant. They need not already be known to be a basis. The unit determinant proves both their independence and injectivity of L on V. A separate highest-weight basis certificate used only to choose candidates is therefore not a premise of this inference. In contrast, a coefficient or sign actually used to construct a column, or a chart correction used to evaluate L, cannot be dropped. The [source audit](common-reduction-lineage.md) records this distinction for the original inputs. Neither a count of formal candidates nor a determinant of test rows on abstract witnesses would suffice.

For the geometric implication, exactness of equivariant lifts in the [matched generator test](../../p05_117_matched_three_generator_test_20261208.md) is needed. The [single-order reduction](../../p05_117_selected_odd_shared_matrix_20261208.md) implies any such lift with nonzero ordinary four-form read would give a nonzero vector in the kernel of L. Thus injectivity rules the lift out; no sufficiency of the pole conditions is being assumed.
