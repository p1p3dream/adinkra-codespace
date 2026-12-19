# Ordinary scalar-U embedding gate for the auxiliary seed

September 13, 2026. Representation-inventory prerequisite, not a completed
source map or off-shell construction. This note reuses the repository's
published inventory transcription and its existing validation; it does not
claim a fresh GPU character proof.

## Fixed engineering convention for this gate

Place the unchanged graviton component at theta16 and give it engineering
dimension0, so U has dimension-8. With Q of dimension1/2, the old gravitino
has dimension1/2. A bosonic auxiliary entering Q psi without a spacetime
derivative has dimension1. A local homogeneous source extraction for such
an auxiliary therefore uses

    theta degree n + 2*(momentum degree q) = 18.

This is a chosen conventional grading for the target-only793 seed, not an
assertion that every possible completion or changed graviton embedding uses
this convention. Derivative-dressed and gauge-subquotient embeddings remain
allowed; they must be explicit rather than identified from tensor names.

## Bare-component obstruction

The exact fixture LOWER_LEVEL_FIXTURES in
`src/eleven_dimensional_prepotential.rs` lists levels0 through16; upper levels
follow by Hodge duality. The existing inventory validation is
`results/adynkra_11d_prepotential_inventory_validation.json`.

Inspection of that declared inventory gives:

- no bare01000, the55-dimensional two-form, at ANY theta level;
-10000, the11-dimensional vector, only at theta16;
- theta18 mirrors theta14 and contains scalar00000 once, three-form00100
  twice, and four-form00010 twice, but neither vector nor two-form.

Consequently the target auxiliary seed

    X = 1 + 2 Lambda1 V + 2 Lambda2 V + 2 Lambda3 V + Lambda4 V

cannot be embedded as independent, undressed theta18 components of a single
ordinary scalar U. This is not a no-go for X as a derivative-dressed
subquotient, for a different seed factorization, or for an enlarged parent.

## One-derivative bottleneck

At momentum degree1 the source level is16. The only Lorentz irreps that
can map through V tensor(-) to a two-form are the vector11, three-form165,
and traceless hook429, from

    V tensor Lambda2 V = V + Lambda3 V + hook429.

The source inventory at theta16 has one vector, two three-forms and no429.
Thus the available first-order two-form maps have the forms

    p wedge v,  i_p A1,  i_p A2.

At generic non-null p, the first supplies longitudinal two-forms of dimension10;
the latter two supply transverse two-forms of dimension45 each. Mapping to
TWO independent two-forms requires two longitudinal copies but the source
has only one vector copy. Hence the first-order ansatz alone cannot surject
onto both full55-dimensional target copies. This is a necessary rank
bottleneck, not construction of a common SUSY-compatible gauge quotient.

Higher derivative orders with n=18-2q, q=2,...,9, are not covered by this
bottleneck. Nor does mere existence of those higher-order channels establish
local surjectivity at the characteristic cone or the origin. A generically
surjective map can still fail the required polynomial-module statement.

## Consequence for the parallel construction task

The all-charge793-seed residual diagnostic is legitimate target-space work.
It does not yet define a scalar-U reduction. Before naming its added fields
as components of U, one must either:

1. construct the allowed derivative-dressed extraction and its gauge kernel;
2. choose a different factorization/auxiliary seed compatible with actual U
   channels; or
3. explicitly change the parent/engineering category.

Do not turn the missing bare vector and two-form channels into a universal
nonexistence theorem. Do not treat the793 seed itself as a complete off-shell
multiplet; the previously established generic Clifford dimension bound already
precludes that. This inventory check makes the missing source embedding a
concrete mathematical obligation rather than a naming convention.
