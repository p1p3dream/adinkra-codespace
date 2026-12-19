# P05: Finite atlas for full-visible rank four, mixed mismatch, outer rank one

For \((0,1)\) or \((1,0)\) at total and visible rank four, assume physical outer projection rank one. Then one physical outer slot must vanish. There are at most **four exact \((TN\text{ three-plane},\text{original graph line})\) pairs per orientation**, two for each choice of the surviving slot. Both literal augmented mismatches must have rank three. The transverse fourth-row lift and the shared core remain open.

The common middle graph vanishes on this chart. The visible factor contains a three-plane in \(TN\). On the rank-one side, the augmented mismatch rows from that three-plane lie in the at-most-two-dimensional probe-only slice. If its middle probe deviation had rank one, quotienting out that output would leave two independent \(TN\) rows with outer probe rank at most one, contradicting the two-plane floor when the middle probes are fixed. If it had rank two, the quotient would leave a nonzero row with both outer probe maps zero, contrary to their joined rank six. Therefore the visible \(TN\) three-plane has zero middle probe deviation and raw outer rank two.

Its two outer-only directions exhaust the probe-only slice. Thus on the rank-one side, projection to the two original graph and two middle probe columns factors through the original graph line. If both physical outer slots were nonzero, outer projection rank one would give them proportional source covectors and a shared rank-one graph line \(g\). Their two projected middle responses must then have the same coefficient relative to \(g\). The exact difference of the two coefficient maps is invertible on either side. Hence one slot vanishes.

The pinned \(TN\) maps \(A,B\) have complementary two-dimensional preimages of their image intersection. For the three-plane in \(TN\), its raw rank-two outer stack has a two-dimensional source kernel \(\langle x(\eta),y(\eta)\rangle\), with \(Ax=By\); its row annihilator is \(\langle Ax,Ay,Bx\rangle\). Let \(T_{\rm slot}\) be the middle-to-outer probe map on the surviving slot and \(g\) the original graph line. That channel's response must lie in the same outer-probe two-plane, requiring
\[
 g [T_{\rm slot}x(\eta),T_{\rm slot}y(\eta)]=0 .
\]
The determinant of this two-square is a square-free homogeneous quadratic in \(\eta\), nonzero at infinity and rank one at both roots. Thus the \(TN\) three-plane and graph line are fixed at each of the two finite points per surviving slot.

Finally, if the zero-graph partner had augmented rank two, the same \(TN\) three-plane argument would force both of its raw directions to be pure outer probes. Its transverse row's surviving physical slot would have to give zero on the two middle probes of the corresponding outer channel. Appending that literal two-column map to the displayed graph-line matrix forces all two-minors to vanish. Those minors and the quadratic have unit gcd in all four cases. Hence the zero-graph partner must have augmented rank three too. No transverse or partner metric fit has been performed.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_mixed_outer_one_atlas.py) · [Receipt and finite quadratics](p05_doublet_carrier_rank4_mixed_outer_one_atlas-20261202.json).
