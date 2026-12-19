# P05: Exact simultaneous graph atlas for rank-three mismatches at most one

Every saturated rank-three branch has been excluded for the fixed \(c=0\) returns. The remaining ordered mismatch pairs are \((0,0),(0,1),(1,0),(1,1)\). Their common graph constraints admit a single constant coordinate change, certified from the literal channel adjoints. The atlas does not impose a saturated cross equation or drop any projective patch.

For a visible row \(u\), write its coordinates in the archived invertible coframe as
\[
 (a_L,a_R,m,k,d_L,d_R),
\]
of sizes \(2,2,2,6,2,2\). The left readouts are \((a_L,m,d_L)\); the right readouts are \((a_R,m\mu,d_R)\), where \(\mu\) is a fixed invertible two-square. The six \(k\) coordinates are in the kernel of all graph readouts, not the four detector-invisible coordinates that were removed earlier.

For a three-plane, side \(i\) has mismatch rank one exactly when each of its three two-component readouts lands in the same row line \(g_i\) and their combined image is nonzero. Cover \(g_i\) by \((1,t_i)\) and \((0,1)\). For mismatch zero put \(g_i=0\). The permitted middle rows then lie in \(g_L\cap(g_R\mu^{-1})\). There are no hidden chart singularities: the outer \(A\)- and \(D\)-slot maps each give a fixed four-coordinate isomorphism, and the compared middle lines are in a common two-dimensional basis.

| Mismatch pair | Ambient dimension for the common three-plane |
|---|---:|
| \((0,0)\) | 6 |
| \((0,1)\), \((1,0)\) | 8 |
| \((1,1)\), coincident transported middle lines | 11 |
| \((1,1)\), distinct transported middle lines | 10 |

In the last case the middle readout must vanish identically on the visible plane, although outer readouts can still give rank one on both sides. In the coincident case the middle readout can have rank zero or one. Requiring a nonzero side readout, rather than treating every plane in a rank-one chart as rank one, retains the correct boundary strata.

## Cross budget on these charts

Let \(t=\operatorname{rank}(C|_{\ker L})\) for one side. Its literal \(16\)-square has rank \(r=5+2s+t\). The rank cap enforces \(t\le4-2s\). For the remaining columns, let \(b\) be the rank of the cross map into the cokernel of that square. Eliminating its nondegenerate block gives a Hermitian block with zero principal corner, cross rank \(b\), and a paired complementary block. The resulting rank is \(r+2b\) plus the rank of the remaining complementary Schur restriction to the kernel of that cross. Thus \(b\le\lfloor(9-r)/2\rfloor\). In particular, when \(s=1\), \(t=0\) permits at most one cross escape, while \(t=1,2\) require **every** cross column to belong to the square image. Neither condition by itself selects the metric or factors the complementary block.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_low_mismatch_atlas.py) · [Coframe and receipt](p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json).
