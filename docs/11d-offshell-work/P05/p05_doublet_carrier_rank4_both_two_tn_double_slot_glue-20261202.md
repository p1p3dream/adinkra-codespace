# Off-sign TN-present (2,2) can enlarge at most one physical outer slot

Scope: fixed c=0, full visible rank four, original graphs (2,2), common middle rank two, and a TN line. Each graph-zero probe slice is the same pure outer line, so each side's middle reads factor through its original graph with respective offsets betaL,betaR.

The middle readouts of the two outer channels depend on disjoint physical slots. For each slot, the two four-row graph-to-middle equations give a four-square on its two left and two right coordinates. Its left kernel contains every actual physical projection onto that slot. If both actual slot projections have dimension at least two, both literal profile squares have rank at most two.

The 32 three-minors of the two profile squares, taken together over the rationals in the eight entries of betaL and betaR, give an exact affine algebra of length six. All four entries of betaL−mu betaR reduce to zero in this ideal, with mu=−I. This establishes gluing without any assumption on graph-stack invertibility or on the TN row apart from the pure-slice condition.

The [signed gate](p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.md) makes gluing impossible on an off-sign response. Thus at most one actual physical outer slot has dimension two or more. With both graph stacks on w invertible, both slots are nonzero and the [both-line exclusion](p05_doublet_carrier_rank4_both_two_tn_offsign_split_no-20261202.md) forces exactly one enlarged slot. This does not bound that slot by two, or provide a transverse lift.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_double_slot_glue.py) · [Exact ideal receipt](p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.json).
