# P05: The singular non-reversal slot-split branch fails the full lift

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned middle, outer projection rank two, and response ranks (2,2). This excludes the singular graph-quartic cases with non-reversal outer plane. It uses the common pure-middle row and an independent paired outer-quotient identity, not the reciprocal signed-slope relation or a metric fit.

## The common probe direction without a reciprocal assumption

By the [slot and axis results](p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no-20261202.md), write E as the two slot lines (1,r) and (1,t), with both slopes nonzero and finite and with 1-rt nonzero. The two middle-to-outer maps are M and JM, where J reverses the amplitudes and M has rank three. Since E and EJ are complementary, their two response planes span the three-dimensional image of M and intersect in a line h.

Take the left kernel row k of M in the four slot coordinates. With a common nonzero denominator omitted, the coordinates of h in the two response bases are respectively

    a0 = k0 - k1 t,  a1 = k2 - k3 r,
    b0 = -k3 + k2 t, b1 = -k1 + k0 r.

Both pairs are nonzero by the rank-two response hypothesis. The exact matrices give the same h from the two pairs. For a TN row to supply this common pure-outer direction it is necessary that Q(h) = det([h N_A; h N_B]) vanish, where N is the two-column kernel of the joined TN outer maps and N_A,N_B are its two halves. This is the same necessary TN form as in the finite atlas.

## No rank-one projected middle profile in this chart

On the normalized two-slot rows, subtract the graph-normalized outer-channel middle reads. On the left this gives a two-vector affine linear in r,t. On the right, after division by the already nonzero r t, it is affine linear in 1/r,1/t. A rank-one projected profile would set the corresponding two-vector to zero. In each case the two-square coefficient determinant is nonzero in the graph field. At its unique point the homogeneous TN form is nonzero. Thus both sides must have a nonzero graph-zero projected middle direction v_i.

## Necessary proportionalities from the full lift

The [transverse atlas](p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.md) allows the fourth row to be chosen pure physical middle at this quartic. Its outer response is zero, so all outer responses of each tensor lie in its own two-plane. The graph-zero slice projects isomorphically to that two-plane. The middle readout on it is a nonzero scalar times v_i times the outer linear functional killing h. On the slot basis the functional is proportional to (-a1,a0) on the left and (-b1,b0) on the right.

Compare the two outer channels against their reversed partners. The common TN lifts cancel, and the fixed baseline on the two physical outer slots after invisible elimination is zero. Project the paired differences to the one-dimensional quotient by im M. If n spans the right kernel of M, the two quotient coefficients on the left are (v_L D_L0 n, v_L D_L2 n), and on the right in partner order they are (v_R D_R2 n, v_R D_R0 n). These two-entry vectors are nonzero because both fixed invisible direction maps into these two coordinates are injective.

The paired equations require the two nonzero outer products, formed from those quotient vectors and the two slot-functional coefficient pairs, to agree up to the nonzero slope scalars. Thus the h coordinate pairs are proportional and the two quotient vectors are proportional. Both determinantal conditions are necessary; the argument does not treat a zero column as a physical nonzero slope.

## Projective exclusion

The h-coordinate determinant is a bilinear equation. As an equation in the last slot, its two coefficient linear forms on the first slot are independent. It therefore gives a projective change of parameter with no indeterminate fibre or denominator exception. Pull back both Q and the quotient-vector determinant along that projectivity. They are homogeneous quartics in the first slot.

At the good split-prime specialization 1049 with i mapping to 426 and graph coordinate 16, both leading degrees are retained and their homogeneous resultant is 968. The projectivity determinant is 637, and both invisible direction injection determinants are 835. Thus the characteristic-zero quartics are coprime over the irreducible graph field, including infinity. This eliminates every candidate in the finite non-reversal atlas, not just its sampled points.

Together with the [reciprocal closure](p05_doublet_carrier_rank4_aligned_reversal_pure_profile_nonpure_no-20261202.md), the outer-rank-two response-(2,2) chart is closed. This does not claim closure of other outer projection ranks or original graph pairs.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_nonreversal_full_lift_no.py) · [Pinned projective resultants and direction minors](p05_doublet_carrier_rank4_aligned_nonreversal_full_lift_no-20261202.json).
