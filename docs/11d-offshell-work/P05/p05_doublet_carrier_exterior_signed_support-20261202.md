# P05: The exterior chiral cross rank forces a shared signed support screen

The [exterior-column reduction](p05_doublet_carrier_rank3_exterior_chiral-20261202.md) identifies the actual \(4\times8\) chiral off-diagonal \(X=(X_0,X_1)\) from the cross block. The spectator slices use the pinned row order. Let \(r=\operatorname{rank}X\) and \(f=\operatorname{rank}[X_0;X_1]\), where the vertical join uses the same four internal coordinates in both slices.

* A semidefinite chiral capacity forces \(X=0\).
* If the chiral capacity has at most one sign of either polarity, \(r\ge2\) requires \(f\le2\). In particular the branch \(r\ge2,\ f\ge3\) requires balanced chiral capacity \((2,2)\) at the \(c=0\) cap of four. This also covers rank-two and rank-three off-diagonals, for which the previous invertible top-block argument is not available.

## Inertia proof and lower-rank alternatives

Write the chiral block as \(\begin{pmatrix}A&X\\X^\dagger&B\end{pmatrix}\), where \(B\) has zero spectator trace. Let \(b=\operatorname{rank}B\), \(S=\operatorname{im}X^\dagger\), and \(d=r-\dim(S\cap\operatorname{im}B)\). Remove the nondegenerate part of \(B\) by congruence. The remaining off-diagonal is \(X|_{\ker B}\) of rank \(d\); its coupling to the zero block contributes a hyperbolic pair for each rank direction. Thus the minimum inertia over \(A\), componentwise and attained, is \((p_B+d,n_B+d)\), and the minimum rank is \(b+2d\).

For a positive or negative semidefinite chiral form, trace forces its bottom block \(B=0\); semidefiniteness then forces \(d=r=0\). For capacity with minority index one, a nonzero \(B\) must be indefinite, and the inertia bound forces \(d=0\). If \(r\ge2\), choosing \(B=0\) is also impossible, so \(S\subseteq\operatorname{im}B\). The positive and negative parts of \(B\) have the same spectator trace. The minority part of rank at most one reduces to a positive form on the internal space of rank at most two, since there are two spectator slices. The majority part has the same reduced support. Hence the image of \(B\), and therefore \(S\), lies in the two spectator copies of a single internal space of dimension at most two. This is exactly \(f\le2\). The checker gives explicit rank-four trace-free controls of both unbalanced orientations with \(f=2\), so the support condition cannot be replaced by a universal exclusion of unbalanced capacity.

For \(r=3\), the rank-four completion condition has only the following bottom alternatives: \(b=2\) with \(\operatorname{im}B\subset S\), which requires balanced capacity; or \(b=3,4\) with \(\operatorname{im}B\supseteq S\). This organizes the low-rank trace search without treating a sampled \(X\) as a decision.

## Consequence for the shared \(s_L=s_R=2\) allocations

If both actual off-diagonals have \(r\ge2,\ f\ge3\), both chiral capacities must be balanced on the **same** allocation. Intersecting this condition with the exact rank-three border-sign receipt gives:

| \(H_{33}\) signature | Prior double-saturated allocations | Both chiral capacities balanced |
|---|---:|---:|
| \(1+,2-\) | 1,440 | 120 |
| \(2+,1-\) | 1,440 | 120 |
| \(3+,0-\) | 720 | 60 |

These are necessary allocation counts conditional on the stated support stratum. They do not certify a feasible cross block or remove a signature from the unrestricted mismatch problem. Any remaining allocation with minority capacity one on a side needs \(r\le1\) or \(f\le2\) on that side. No prior root, rank-two audit, or zero-mismatch search was repeated.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_exterior_signed_support.py) · [Receipt and exact controls](p05_doublet_carrier_exterior_signed_support-20261202.json).
