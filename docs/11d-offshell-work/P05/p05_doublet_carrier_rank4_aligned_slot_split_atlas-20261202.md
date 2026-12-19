# P05: The slot-split response chart has finite TN fibres and four transverse exceptions

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned common middle, and outer projection E of rank two across the kernel of that middle covector. Both middle-to-outer response ranks are two. The [slot exclusion](p05_doublet_carrier_rank4_aligned_outer_two_slot_no-20261202.md) makes E a direct sum of one first-slot and one last-slot line.

## Two TN lines at most over each reversal-invariant plane

For a reversal-invariant E, write the first-slot line as (p,q) and the last-slot line as (q,p), in homogeneous coordinates. This includes every surviving E away from the aligned singular graph quartic. The two outer probe responses then have the same two-plane R.

With zero TN middle deviation on both sides, a nonzero TN row has its two outer responses A and B in R. If those responses are dependent, write both as multiples of h, with h a line in R. Let N_A and N_B be the upper and lower halves of the two-column kernel of [A B]. Then h must satisfy

    det([h N_A; h N_B]) = 0.

The two-vector rows are never simultaneously zero for nonzero h: the exact four-square [N_A N_B] is invertible. Each root therefore pins a unique pair of proportionality coefficients and hence a unique TN line, since [A B] is row-injective.

In the two coordinates of R the determinant is a binary quadratic. Its three coefficients are bihomogeneous of degree (2,2) in the graph line and first-slot line. The checker gives the unit Gröbner basis for the ideal of these three coefficients on each positive-dimensional affine patch, and a nonzero coefficient at the double-infinity corner. Thus a binary form never vanishes identically. For each reversal-invariant E with response rank two, the dependent-TN family gives at most two projective lines, counted with multiplicity. This does not bound the independent-TN family by this conic.

On the two generators of E the graph-plus-middle residuals on opposite sides are negatives of each other, after eliminating their graph amplitudes with the homogeneous slot coordinates. So the projected graph-plus-middle rank on E drops from two to one on both sides together. This is a statement about E only, not automatically about the transverse row.

## Transverse outer expansion has only four graph coordinates

If the full visible plane has an additional physical outer direction beyond E, at least one of its full physical slots has rank two. Apply the rank-two slot's graph-plus-middle normals to the other full slot. These are the same literal normals as in the slot exclusion. Away from the roots of the other-slot determinant F, the other slot would have to vanish entirely, contradicting the rank-one slot inside E. Thus the extra direction is possible only at the four roots of F.

At these roots F is coprime to the singular graph quartic, so E is reversal-invariant. The complementary full slot is forced to a single line. It pins E, and the checker verifies graph-plus-middle rank one on this pinned E on each side. At any other graph coordinate, the outer projection of the entire visible four-plane is exactly E. There the transverse fourth row can be chosen with pure physical middle projection, after subtracting lifts of E. This reduction includes the singular, non-reversal E chart, since F is coprime to the singular graph quartic.

The result constrains the next probe lift and keeps the four transverse exceptions explicit. It does not establish a full lift, a shared metric, or a core-rank pass.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_slot_split_atlas.py) · [Conic coefficients, patch checks and exceptional factors](p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.json).
