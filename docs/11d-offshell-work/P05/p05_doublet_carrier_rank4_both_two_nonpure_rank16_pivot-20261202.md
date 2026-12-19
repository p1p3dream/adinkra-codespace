# Neither-pure (2,2): one exact rank-sixteen pivot for both transverse generators

Scope: the regular TN-free neither-pure H chart with invertible joined graph, nonzero reciprocal scale product p, and first-entry deviation normalizations. This constructs the complete saturated consistency ideal on the chart and verifies the component-local bound. Its global dimension or emptiness over all normal components is not computed here.

## The pivot is triangular, not sampled

In the [sign-free system](p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent-20261202.md), use the two actual H translations to set the first coordinate of each middle deviation to zero. Order the remaining 16 unknowns as the two remaining deviations, eight rescaled physical outer coordinates, and six common TN shift coordinates.

Use two middle normals, eight middle-to-outer equations, then six left TN target coordinates selected by a fixed unit minor of the literal joined TN map. The pivot matrix is block triangular:

1. The middle normals solve the two deviations with diagonal entries equal to the second coordinates of the two middle normals.
2. The middle-to-outer rows solve the eight physical outer coordinates with the invertible joined middle-to-outer matrix, transposed in the column convention.
3. The six selected TN rows solve the common shift, with coefficient p times the fixed TN minor, transposed.

Thus det A0 is exactly the product of those two normal coordinates, the joined physical determinant, the fixed TN determinant, and p⁶. The proof uses the literal zero blocks from the sign-free system. In particular there is no interior coefficient-rank drop on this pivot chart. The excluded middle pivot or zero-product boundaries, and response or joined-graph failures in the earlier H parametrization, are separate.

## All residual rows, using the same solve for both right sides

Put the transverse basis inputs in one two-column right-hand side B. Partition the equation matrix and B into selected rows and all 14 remaining rows. Consistency is exactly simultaneous vanishing of the 14×2 matrix

    (det A0) B_rest − A_rest adj(A0) B0.

There is no freedom to pick different signs or graph offsets for the two columns. The omitted two variable columns are precisely the coordinates fixed by the H translations; no equation row was dropped from the residual test. This is equivalent to the [pinned quotient](p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.md), but produces a single elimination matrix for both transverse generators.

Let I_H be the chart equations for the response profiles and closed reciprocal H incidence, with the projective scale line normalized on its chosen pivot. Add all 28 scalar residual numerators above after clearing the chart denominators. Saturating the resulting ideal by the product of the H chart pivots, the normal and TN pivots, det A0, and p gives the closure of exactly the transverse-compatible points in this open chart. Saturation is required before interpreting a zero-product or vanishing-pivot component. This specifies the ideal; it does not substitute a modular empty screen for computing its global saturation.

The checker evaluates the same triangular solve at the two existing witnesses, checks its determinant formula and all residual rows for both right sides, and cross-checks the first four normal residuals against the pinned quotient. At each smooth witness both residual columns are nonzero. Thus the common vanishing closure has dimension at most one on each feasible surface component containing a witness. Nothing here asserts a global bound of one on the undetected components. The [local boundary exclusion](p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_deviation-20261202.md) is separate and now closes the eight previously unresolved rational joined-graph reductions, not the unrestricted complex boundary.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank16_pivot.py) · [Common pivot receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank16_pivot-20261202.json).
