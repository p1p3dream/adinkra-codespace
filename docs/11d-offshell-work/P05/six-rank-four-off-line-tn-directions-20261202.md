# Off the difference-drop line: at most three TN directions per pure-outer graph root

The [drop-line proof](p05_doublet_carrier_rank4_pure_outer_core_drop_line_no-20261202.md) excludes the whole line. Elsewhere in each of the four pure-outer graph fibres the unreversed common difference has rank two, by the [cut atlas](p05_doublet_carrier_rank4_pure_outer_core_cut_atlas-20261202.md). The visible hyperplane meets the fixed TN plane in a line q = x t0 + y t1.

If its two TN probe rows are independent, the [radical test](p05_doublet_carrier_rank4_pure_outer_core_anchors_no-20261202.md) already pins q to a single direction. For dependent rows, use two pivot columns on their common response plane, and write the first-channel rows of t0,t1 as A0,A1 and the last-channel rows as B0,B1. Dependence is exactly the binary equation det(xA0+yA1, xB0+yB1)=0. Over each graph coefficient field its discriminant is nonzero, the two sides give proportional quadratics, and the pinned independent direction is not a root. This computation uses homogeneous coordinates, so axis roots are not discarded.

Thus there are two distinct complex dependent directions and one independent direction to consider per graph root. They are necessary possibilities, not successful lifts. Each fixes the TN line but leaves three shifts: each physical generator can be lifted modulo q by one free coordinate in TN/q. Further equations must be checked with the same nonsingular metric across both tensors.

[Checker](../../../scripts/offshell11/p05_six_rank_four_drop_line_fixed_slots.py) (option `--off-line-directions-out`) · [Exact quadratics and independent directions](six-rank-four-off-line-tn-directions-20261202.json).
