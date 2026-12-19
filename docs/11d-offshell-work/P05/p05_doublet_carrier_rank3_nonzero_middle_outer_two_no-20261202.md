# P05: Outer rank two over the common-middle kernel is excluded

In the remaining rank-three chart \((1,1)\) with aligned nonzero common middle, let \(W\) be the visible two-plane killed by the common middle covector. Its physical outer projection cannot have rank two. This leaves only **outer rank one** over \(W\); rank zero was already excluded by the \(TN\) two-plane bound.

If the outer projection has rank two, the middle-channel outputs of \(W\) on the four outer probes have rank at most one on each side. The middle graph is zero on \(W\), and the combined mismatch has only one probe-only direction. The maps to those four probes depend only on the physical outer slots; their joined eight-square is invertible. Thus the projected two-plane must contain a line in each side's probe kernel. In coframe coordinates the two determinant conditions are precisely those of the finite line atlas. Alignment leaves its four finite quartic roots only, with a prescribed outer two-plane at every root.

Now use a **different projection** of the eight-column augmented mismatch: keep the two original graph columns and the two middle probe columns, in the first and last channels on \(W\). This gives a \(4\times4\) matrix. Each of its entries depends only on the prescribed outer two-plane: the graph readouts use the outer slots, the outer-channel middle-probe constants use only those same slots, and the invisible coefficients vanish on those cells. It cannot be changed by either physical invisible pair or by a lift into the six \(TN\) coordinates.

This matrix has a pinned three-square minor whose determinant is a **unit modulo the aligned quartic** on either side. Its exact polynomial inverse is in the receipt. Therefore the actual augmented mismatch has rank at least three on each of the four roots, in contradiction with the rank-two budget of the literal \(22\)-square.

No shared inverse metric was fitted. The argument does not test the distinct outer-rank-one branch or repeat any saturated or zero-graph run.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_nonzero_middle_outer_two_no.py) · [Receipt and exact field inverses](p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.json).
