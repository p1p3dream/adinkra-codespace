# P05: All four pure-outer graph fibres are closed

Scope: total and visible rank four, fixed c=0, original graph ranks (1,1), augmented ranks (3,3), aligned nonzero common middle, and two pure-outer probe slices. The [four-point atlas](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.md) supplies exactly the graph points for this stratum. This excludes the entire stratum without fitting a metric or discarding any lift freedom. Non-pure probe slices are not covered.

The [low-difference line](p05_doublet_carrier_rank4_pure_outer_core_drop_line_no-20261202.md) and [dependent TN directions](p05_doublet_carrier_rank4_pure_outer_dependent_tn_no-20261202.md) are already excluded. Outside that line the difference rank is two, so the common TN middle row is in each core's radical. When both TN outer outputs are independent, the [exact graph fit](p05_doublet_carrier_rank4_pure_outer_core_anchors_no-20261202.md) pins the TN line q. Only its three physical lift shifts were left.

## Cancel the unknown metric in different-channel blocks

Pure middle on q is already in the augmented kernels. Its radical equation fixes the entire inverse-metric row on q. On each side the two TN outer outputs span the outer probe plane. The fixed middle-to-outer baseline on q factors through the original graph with scalar beta, so for any physical row v the radical equation gives

    X(q,v)/2 = G11(q,v) - beta alpha_middle(v).

The right-hand side is the same fixed ambient covector on both tensors. Its value at q is nonzero and real. Subtract multiples of q to choose a reference for each of the three physical rows and for the TN complement that is metric-orthogonal to q. This does not change any candidate visible plane. In this frame the three shifts x0,x1,x2 remain arbitrary. The pinned q has a nonzero first TN coordinate in every graph field, so the selected complement covers the entire allowed projective TN chart.

For each channel and each graph-zero physical row in that channel, add multiples of q in the two outer channels to kill its outer probes. The independent TN outputs make these two corrections unique. This constructs literal rows of the augmented kernel. Between such rows with physical support in different channels, every term from the unknown three-square metric cancels. Only the known q norm and the fixed baseline survive. Conjugate shifts are treated as independent variables y0,y1,y2, a relaxation of Hermiticity.

At the two rational graph points, four nonzero 2-minors of these off-diagonal blocks generate the ideal

    (x0, x1, y0, y1).

At the quadratic graph points the single off-diagonal blocks do not suffice. Concatenate the two cross blocks with the same physical row channel, or the same physical column channel. They are still metric-free and still have rank at most one. The 16 nonzero 2-minors give an exact standard basis from which x0,x1,y0,y1 all reduce to zero. This computation is in the degree-four field of the real quadratic graph coordinate and i, hence covers both real graph roots.

## A fixed three-space gives the last inconsistency

Every surviving lift must therefore contain the two unshifted outer rows and q. The orthogonalization above changed the two rows only by multiples of q. Thus the same three-space C = span(e0,e1,q) is present in all remaining planes, irrespective of the third shift.

Restrict the two original rank-one core caps to the kernels on the channel copies of C. Reverse the right outer channels, which preserves the shared metric term. The common kernel on C has dimension four and the exact baseline difference has rank two. Its radicals then give a necessary joint affine system for the nine entries of the same restricted metric. Its coefficient rank is eight and augmented rank nine in all three coefficient fields. This already contradicts the linear equations, even without requiring metric nonsingularity.

Thus all four pure-outer graph fibres are excluded, including all three shift freedoms and the exceptional TN strata. The original (1,1) branch with non-pure probe slices, and other original graph pairs, remain separate.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_pure_outer_core_anchors_no.py) (options --pinned-rational-out and --pinned-quadratic-out) · [Mixed-channel minor routines](../../../scripts/offshell11/p05_doublet_carrier_rank4_pure_outer_pinned_no.py) · [Rational receipt](p05_doublet_carrier_rank4_pure_outer_pinned_rational_no-20261202.json) · [Quadratic receipt](p05_doublet_carrier_rank4_pure_outer_pinned_quadratic_no-20261202.json).
