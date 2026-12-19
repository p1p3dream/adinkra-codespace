# P05: Original mismatch zero cannot partner original mismatch two at full rank four

For fixed \(c=0\) and total and visible rank four, **the original graph pairs \((0,2)\) and \((2,0)\) are excluded**. This uses the literal six-probe rank cap and common visible plane, not a choice of shared metric.

On an original rank-two side, augmented rank at most three leaves at most one probe-only direction in the augmented mismatch row space. The actual zero-graph partner kills the common middle graph. Consequently all middle-channel rows on the rank-two side are probe-only, so their raw projection to the four outer probes has rank at most one.

In the two-sided coframe, that zero partner also restricts the physical outer rows to the four-dimensional space of the rank-two side's two outer readouts. The literal middle-to-outer-probe map on that space is an invertible four-square. Its determinant is exactly
\[
 -626970389062515531109973162719633/311100379543127818700187091200
\]
in both orientations. Thus the physical outer projection itself has rank at most one. Since the common middle graph vanishes, the visible four-plane then contains at least a three-plane in \(TN\). Already a two-plane in \(TN\) requires two actual probe directions, but the original rank-two side has room for at most one. Contradiction.

Two further implications with zero common middle readout follow from the invertible joint middle-to-outer map on all eight physical outer coordinates:

* With \((2,2)\), both sides can read at most one probe-only direction. The physical outer projection would have rank at most two and would contain a \(TN\) two-plane in its kernel. This is impossible. Thus \((2,2)\) requires nonzero common middle readout.
* With \((1,2)\) or \((2,1)\), that outer projection must have rank at least three by the rank-two side's \(TN\) bound. It has rank at most three by the two probe-only budgets. Therefore it has rank exactly three and the original rank-one side must have augmented mismatch three as well. This is a constraint, not a closure.

No residual rank-three or saturated-original case was replayed. Remaining full-rank-four original pairs are \((1,1),(1,2),(2,1),(2,2)\), subject to these and the previous augmented budgets.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_zero_two_no.py) · [Receipt and inverted four-squares](p05_doublet_carrier_rank4_zero_two_no-20261202.json).
