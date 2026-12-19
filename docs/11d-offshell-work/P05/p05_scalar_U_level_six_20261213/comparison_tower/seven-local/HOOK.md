# Linear price for nonzero hook surpluses

**Result.** In the FIVE-MIXED setting with top S^s + Z^z only, write h_j=d(H_j), j=1,2,3,4, and d=d(G4). Then

    d >= dim(intersection A_j) + dim(intersection D_j)
      >= z - h_1 - 2h_2 - 2h_3 - 2h_4.

Here A_j,D_j are the two hook kernel multiplicity spaces, and the intersections run over the four hooks. Thus d+h_1+2h_2+2h_3+2h_4>=z. The first bound is sometimes sharper and implies d>=0. The all-tight specialization is d>=z. No support, cap, or existence assumption at equality is used. The proof also allows signed hook surpluses whenever the underlying character and kernel conditions hold.

## Keep the residual G4 pairing

Let E be the S multiplicity space, J the Z multiplicity space, and a_j=dim A_j, b_j=dim D_j. Set B_j=Ann(D_j) in J and put

    A = intersection A_j,    D = intersection D_j,
    ell_j = dim B_j - dim A_j = z-a_j-b_j <= h_j.

The last inequality is the zero-product capacity bound on each hook. Every adjacent hook edge gives A_j contained in B_(j+1) and A_(j+1) contained in B_j. The H4 loop gives A_4 contained in B_4 and ell_4>=0. These statements use the same common Z multiplicity marking and the nonzero scalar transfers of FIVE-MIXED. Exact annihilator equality at H4 is not assumed.

Write K,K' for the full opposite kernels on G4. The cross pairings between H4 and G4 give

    K contained in E+B_4,      K' contained in E*+Ann(A_4).

The diagonal G4 transfer pairs E with E* and J with J*, by a nonzero scalar on each spectator. On the two indicated ambient subspaces its perfect quotient is

    (E+B_4)/A_4   paired with   (E*+Ann(A_4))/D_4,

of dimension s+ell_4 on each side. This is the point at which the nonzero Z diagonal coefficient is used if ell_4 can be positive. The images of K,K' in that perfect quotient annihilate one another, so their dimensions sum to at most s+ell_4.

The fixed unit charge under (3,-1,-1,-1) rules out a pure vector in K intersect A: all its hook projections and G4 vanish, while Z has weight 12 and G1,G2,G3 peak at 6,8,10. The same test on the opposite side gives K' intersect D=0. Thus the discarded kernel dimensions when passing to the quotient satisfy

    dim(K intersect A_4) <= a_4-dim A,
    dim(K' intersect D_4) <= b_4-dim D.

Combining these with ell_4+a_4+b_4=z gives

    dim K + dim K' <= s+z-dim A-dim D.

The zero product on G4 also gives dim K+dim K'>=s+z-d. Consequently d>=dim A+dim D. Quotienting the two radical subspaces together is important: paying separately for the two residual directions would unnecessarily subtract another ell_4.

## Price the intersection loss along the chain

Since D is the annihilator of the sum of the B_j,

    z-dim A-dim D = dim(sum B_j) - dim(intersection A_j).

Start at j=4, where that gap is ell_4. Add k=3, then 2, then 1 in turn. Let W be the current intersection and U the current sum. Before adding k, W is contained in B_(k+1) and A_(k+1) is contained in U. For k=3 this is the H4 loop. For k=2,1 it follows because A_(k+2) is in the current intersection list and B_(k+2) is in the current sum list, and both transfer inclusions hold across the (k+1,k+2) edge. Also A_k is contained in B_(k+1) and A_(k+1) is contained in B_k.

Thus adjoining A_k can shrink W by at most dim B_(k+1)-dim A_k, since W and A_k both lie in B_(k+1). Adjoining B_k grows U by at most dim B_k-dim A_(k+1), since both contain A_(k+1). The total increase of the gap is at most ell_k+ell_(k+1). Telescoping all three additions gives

    dim(sum B_j) - dim(intersection A_j)
       <= ell_4 + (ell_3+ell_4) + (ell_2+ell_3) + (ell_1+ell_2)
       = ell_1 + 2ell_2 + 2ell_3 + 2ell_4
       <= h_1 + 2h_2 + 2h_3 + 2h_4.

This is a hand proof using only the documented mixed transfers, exact capacity inequalities and the same torus separation. No inventory, fit, rank calculation, or other computation was used.
