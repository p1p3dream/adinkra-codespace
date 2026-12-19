# Neither-pure (2,2): the eight shared-response boundaries through 13⁶

Scope: the eight rational joined-graph rank-three boundary residues left in the [graph-pivot test](p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.md). This is a finite congruence obstruction over the chosen split completion, not a global or exact characteristic-zero exclusion.

Use x0=y0=1 as the normal chart and normalize one unit entry of the full 20-vector of offsets and scales to one. Keep the other 19 offset/scale coordinates and all six normal coordinates free. The response lines are recovered by the fixed unit three-square pivots. No joined-graph inverse is used, and neither the equality of the two response lines nor the rank of the lifted joined graph is imposed on higher digits.

The chart equations are both profile determinants, 16 shared H readout equalities, four H TN constraints, eight pinned profile equations, the closed reciprocal quadric, 16 paired transverse target equalities, and four transverse TN constraints. This is 51 equations in 25 coordinates. The polynomial transverse comparison retains the common product multiplier, so it is defined even when that product is zero.

## Exhaust all next digits, not sampled deformations

At each residue the checker computes the full Jacobian over F13. Substitution of x+13 e_j into the unit-denominator formulas computes the j-th column by exact differences modulo 13². For a solution x_k modulo 13^k, the full system modulo 13^(k+1) is exactly equivalent to the affine digit system

    J delta = −F(x_k)/13^k  mod 13.

The Jacobian is fixed on the residue class. The checker enumerates every solution of each such digit system and evaluates the original rational equations on every returned child. No next digit is chosen ad hoc, and no discarded digit is recovered by fitting more coordinates. The receipt records the final jets, the selected Jacobian pivots and a digest for each intermediate level.

| Initial boundary cases | Jacobian rank | Jets per case modulo 13², 13³, 13⁴, 13⁵, 13⁶ |
| --- | ---: | --- |
| Four two-amplitude, zero-product lines | 25 | 1, 1, 1, 1, 1 |
| Two offset-only lines | 25 | 1, 1, 1, 1, 1 |
| Two offset-only lines | 24 | 13, 26, 26, 26, 26 |

In **every** jet through 13⁶, both deviation scales t_L and t_R are zero modulo the current power. In the rank-25 offset-only cases, all four scale entries are zero to that precision. In each rank-24 case, the amplitude scale vectors vary across the 26 deepest jets, while both deviation scales still vanish. Those are explicit boundary jets, not lifted nonzero reciprocal scales.

This rules out an unramified lift in these charts whose projective deviation scale has valuation less than six. At each rank-25 residue a unit square Jacobian also makes the chosen 25-equation subsystem have a unique local root, even after passing to a complete extension with the same residue point. Every exact solution there must be that root, but the finite digits alone do not prove its deviation scales are identically zero or that it satisfies all 51 equations in characteristic zero. The two rank-24 cases are not covered by that uniqueness statement; ramified deformations there are not tested by this integer-digit tree.

The blocker is now explicit: prove exact vanishing or inconsistency on the six isolated subsystems, and handle the two rank-24 directions without replacing a finite congruence by an exact exclusion. No metric or new transverse candidate is claimed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_jets.py) · [Congruence receipt](p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_jets-20261202.json).
