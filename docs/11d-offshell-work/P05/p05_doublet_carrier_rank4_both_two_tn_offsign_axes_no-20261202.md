# TN-present (2,2): neither zero-response axis admits a lift

Scope: fixed c=0, full visible rank four, original graph ranks (2,2), common middle rank two, and a TN line. Let w span the physical outer image of the middle kernel, and h be the common pure outer probe line. This excludes [a:b]=[1:0] and [0:1] in the two responses (a h,b h) on w. It does not decide the off-sign interior ratios.

The [graph-drop atlas](p05_doublet_carrier_rank4_both_two_tn_graphdrop_atlas-20261202.md) has no rank-drop point on either response axis: the a=0 boundary ideals are unit, and b=0 is not a root of either normalized eliminant. Thus both graph stacks on w are invertible, and the corresponding graph-to-middle offsets are determined by its literal middle reads. The [two-line exclusion](p05_doublet_carrier_rank4_both_two_tn_offsign_split_no-20261202.md) and [double-slot test](p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.md) require exactly one enlarged actual outer slot.

Fix the axis and the enlarged slot. Reconstruct w from the inverse joined readout on (h,0) or (0,h). The allowed space of the enlarged slot is the left kernel of its graph-to-middle profile square. It must have rank at most two as a square. Impose its three-minors with the TN dual quadric, saturating by both invertible graph determinants. The three leading-coordinate boundary charts are empty. The finite normalized chart has a square-free degree-12 eliminant with factors of degrees 2,2,4,4 over the Gaussian rationals, and the lexicographic basis reconstructs h. In each of these exact fields the allowed enlarged slot has dimension two and the other slot dimension one. All four axis/slot combinations are covered.

To test the full transverse freedom, subtract w from each transverse row as needed to make its physical outer part zero in the small slot. Its enlarged-slot component is then T(m), an arbitrary linear map from the two-dimensional physical middle coordinate m to the two-dimensional allowed enlarged slot. Leave the TN additions free. Modulo h, the middle-channel reads give the two outer graph offsets gammaL=T F_big and gammaR=−T G_big, using the actual middle transport −I. The corrected baseline and invisible terms on w cancel when the outer channels are paired in reverse order, so the remaining conditions are

    w_L0 T F_big + w_R2 T G_big = 0,
    w_L2 T F_big + w_R0 T G_big = 0                 modulo h.

They form a six-by-four homogeneous system for T. Exact elimination in each degree-two or degree-four field gives coefficient rank four. Thus T=0: the assumed enlarged physical slot cannot occur. This contradiction uses all transverse parameters allowed by the profile and does not fit a metric or select TN lifts.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_offsign_axes_no.py) · [Field and rank receipt](p05_doublet_carrier_rank4_both_two_tn_offsign_axes_no-20261202.json).
