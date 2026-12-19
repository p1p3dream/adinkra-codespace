# P05: The entire rank-three double-zero mismatch chart is excluded

**There is no rank-three solution with \((s_L,s_R)=(0,0)\)** for the fixed \(c=0\) returns. The proof uses the literal six-probe \(22\times22\) square, but no restriction on the initial core rank or metric signature. The other low mismatch pairs \((0,1),(1,0),(1,1)\) are not covered.

Write \(Q=P^\dagger\) on the forced visible kernel \(TN\). Let \(Z_0=2iQT_m\), and let \(Z-Z_0\) be the deviation of the two physical invisible rows from this value. The raw adjoint mismatch of the six probes splits into a middle block, of rank \(\operatorname{rank}(Z-Z_0)\), and a separate outer block. At \(Z_0\), the latter is the vertical stack of \(QA\) and \(QB\). The fixed maps \(A,B:\mathbb C^4\to\mathbb C^6\) are injective and their images span six dimensions. The two matrices \(x,y\) spanning the paired preimages with \(Ax=By\) have an invertible four-square join \([x,y]\).

The literal bottom six-probe factorization makes the enlarged rank \(5+2\hat s+\operatorname{rank}(C|_{\ker\widehat L})\), where \(\hat s\) is the sum of the two raw probe mismatch ranks on this graph-zero chart. Thus \(\hat s\le2\).

* **Middle rank two:** the outer block must vanish. Then both \(QA\) and \(QB\) have image inside the at most two-dimensional image of \(Z-Z_0\). This contradicts \(\operatorname{rank}[QA,QB]=3\).
* **Middle rank one:** the outer rank is at most one. Write the outer correction with common output column \(z\), and the stacked raw residual with common row \(r\). Then \(QA=q_0r-z a_0\), \(QB=q_2r-z a_2\). Rank three of the horizontal join forces \(q_0,q_2,z\) independent. Comparing \(QAx=QBy\) yields \(rx=ry=0\), hence \(r=0\), contradicting the required independence.

Therefore the middle raw mismatch vanishes and \(Z=Z_0\). The raw outer rank is at least two: otherwise a three-dimensional subspace of the four-column source would map under each of \(A,B\) into the same three-plane \(\ker Q\), contradicting their two-dimensional image intersection. Hence \(\hat s=2\) and \(C|_{\ker\widehat L}=0\). The entire middle channel lies in that kernel, so the middle core is zero and the inverse metric is fixed by \(G_{11}\).

The remaining outer raw rank two gives the projective incidence from the earlier no-zero-escape proof: for a nonzero homogeneous pair \(\eta\), \(\ker Q=\langle Ax(\eta),Ay(\eta),Bx(\eta)\rangle\). The two outer covectors killing the probe mismatch have four pairings with the fixed outer Hermitian form. Vanishing of the compressed core forces all four to be zero. Their exact coefficient matrix on \(\eta\eta^\dagger\) is invertible on either tensor side, a contradiction. No assumption about the original outer or total core rank enters this last step.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_double_zero_closed.py) · [Receipt](p05_doublet_carrier_rank3_double_zero_closed-20261202.json).
