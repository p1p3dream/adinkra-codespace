# Neither probe sign lifts when the outer projection of ker(m) has rank one

At fixed c=0 and visible rank three, consider the last aligned (1,1) graph chart with nonzero middle covector m. **The outer projection of ker(m) must have rank two.** In particular only the four aligned graph points of the finite projected atlas can survive. Their full lifts are not decided by this test.

Suppose that projection has rank one, with physical generator w and common TN line q₀. By the [signed pencil calculation](six-rank-three-aligned-probe-sign-20261202.md), the two middle-channel outer responses on w are (h, εh), where h is a nonzero four-entry row and ε is +1 or −1. At a fixed graph point g=(x,y) the signed physical generator has exactly the four slot amplitudes

    w = (p, q, εq, εp)    in (A_left, A_right, D_left, D_right).

Here each amplitude multiplies the left or transported right graph row as appropriate. The checker verifies this signed identity for arbitrary homogeneous g,p,q. It exhausts the solutions because the signed left kernel has dimension two at every g, and the invertible joint probe map identifies that kernel with the signed generators.

On either side the augmented row space has dimension two; the part with zero graph is the one-dimensional probe line supplied by q₀. This line has zero in the two middle probe columns and outer part h. Therefore projection onto those two middle probe columns factors through the one-dimensional graph output. This holds for both outer channels on a lift of w. Neither invisible coefficients nor the TN part of the lift contribute to these particular entries, as verified from the literal matrices.

Write v₀,v₂ for those two-entry rows, and a,d for the graph amplitudes of the first and last channels on that side. Necessarily d v₀ − a v₂ = 0. There is no division by a or d. These equations on the two sides give a four-by-two homogeneous system M(p,q)(x,y)ᵀ=0. For either sign its two-minors have homogeneous gcd

    p q (18216 p² − 39949 p q + 18216 q²).

This leaves four possible projective amplitude ratios. For the finite chart p=1, take the perpendicular of the first row of M as the candidate graph g, and reconstruct the resulting h. If that first row vanished, the reconstructed h would be zero and its TN determinant would vanish too. In fact, for N spanning ker[A B] of the TN outer maps, det(stack(h N_top, h N_bottom)) has a polynomial inverse modulo the finite cubic. This both verifies that the row determines g and excludes every finite ratio: a nonzero TN row with outputs in h requires that determinant to vanish. The p=0 point has rank-one M and fails the same determinant test directly, for both signs. The graph parameter always remained homogeneous, so graph infinity is included.

This excludes the entire outer-rank-one case without assuming a metric, core rank, or positivity. [Exact checker](../../../scripts/offshell11/p05_six_rank_three_signed_outer_middle_no.py) · [Receipt with both polynomial inverses](six-rank-three-signed-outer-middle-no-20261202.json).
