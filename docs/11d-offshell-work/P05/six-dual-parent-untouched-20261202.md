# Test the untouched fields before designing another parent

The [two-scalar dualization](p05_doublet_dual_scalar_parent-20261202.md) supplies an actual local change of gauge with an algebraic current Hessian and matches wave arrows in both directions. It changes the pure-time quotient from 44|80 to 50|80: two scalars are replaced by two spatial three-form quotients of dimension four each. With the specified arrows, the full-section component maps distinguish only 16 of 80 generated fermionic directions and 10 of 50 bosonic inputs. This is a failure of strict forward embeddability, not a failure of scalar/form wave duality.

There is a stronger reason not to retune the two dual columns. At pure time the old nonscalar fields remain present, with the same arrows and the same old odd gauge quotient. Test those inputs without using any arrow of the dual scalars. The following are exact evaluations over the Gaussian rationals; ranks for the two graded Clifford simple types are computed before evaluating their maps on common image coordinates.

| Untouched old inputs | Inputs | Generated odd | Simple-map dimensions | Separated odd | Separated even |
|---|---:|---:|---|---:|---:|
| Scalars alone | 8 | 40 | 32, 32 | 32 | 4 |
| One-forms alone | 24 | 64 | 4, 0 | 32 | 16 |
| Two-forms alone | 12 | 40 | 0, 8 | 40 | 12 |
| All nonscalars | 36 | 72 | 2, 0 | 16 | 8 |

Thus even the old **one-forms alone** obstruct any scalar-only parent leaving those input and output gauge classes embedded, regardless of new scalar gauge arrows. Conversely the old scalars alone also obstruct an otherwise changed system if they remain unchanged in this technical sense. For fixed old transformations this requires genuinely independent new responses on **both the scalar restriction and the one-form restriction**, or an actual change to the respective field/gauge embeddings. A nonzero new row which is the same postcomposition of all old arrows on the restricted sector does not suffice. For an exclusively ordinary three-form-sourced attachment the requirement falls on its scalar and one-form channels, not on the absent metric contributions. The two-form stand-alone positive is one-sided and at one fibre; it is not a closed physical submultiplet or a proof of sufficiency for a combined model.

These tests do not assume the retained subspaces are charge-invariant. They require the old bosonic inputs and generated odd directions to survive as genuine classes in the hypothetical completion with the same restricted arrows, or with a common graph on their outputs. A resolution changing those identifications must be judged on its own chain. [Checker](../../../scripts/offshell11/p05_six_dual_parent_untouched.py) and [exact output](six-dual-parent-untouched-20261202.json).

**Independent review, 2 December:** The reviewer inspected the proof and checker without replaying the ranks or revalidating the separate dual-parent action and wave dictionary. The scalar and one-form obstructions hold independently: leaving either restriction unchanged, or adding only a common redefinition of its old fermion outputs, preserves that obstruction. One new sector could address both; there is no requirement to change every flavor or introduce two distinct fermions. For a changed gauge complex the conclusion applies only when the specified old inputs and generated odd classes still inject into its pre-Euler quotients with the same restricted arrows on a common section. Matching physical waves alone does not establish these injections.
