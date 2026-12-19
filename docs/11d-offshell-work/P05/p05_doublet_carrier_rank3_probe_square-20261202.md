# P05: The full six-probe square forces a mixed outer core on the double-zero chart

For rank three at fixed \(c=0\), adjoining the six fixed chiral-free probes to the protected \(16\)-square gives a **literal \(22\times22\) test**. Its combined mismatch has rank at most two. On \((s_L,s_R)=(0,0)\) with total core rank two, the combined mismatch has rank exactly two on **each** side. The outer core consequently has inertia **\((1,1)\)**. This excludes the semidefinite outer-core variants of this smaller-mismatch branch, not the surviving mixed core.

## The bottom six-probe transfer

Use \(V,L\) for the original top and mismatch factors and \(M=\operatorname{diag}(4J,2J,4J)\). Let \(B_0\) be the baseline top-to-probe block and write the literal mixed cross transfer as \(VN\), using the two physical invisible rows and the fixed channel coefficients. The checker binds the previously unused **entire probe-principal block**:

* Its baseline is \(B_0^\dagger S_0^{-1}B_0\).
* Its transfer involves only the four cells of the applicable invisible pair of \(H_{33}\). The exact block is \(-N^\dagger M^{-1}N\); coefficient matching gives three identical copies of the invisible two-square with weight \(-1/2\). No chiral coefficient survives on these six-by-six cells.

Thus the update on the enlarged square uses the same \(M\). After subtracting the extended baseline graph, the combined mismatch is, up to block signs,
\[
 \widehat L=
 \begin{pmatrix}
 L\\ B_0^\dagger S_0^{-1}V+N^\dagger M^{-1}
 \end{pmatrix}.
\]
Its rank \(\hat s\) obeys
\[
 \operatorname{rank}(22\text{-square})=5+2\hat s+
       \operatorname{rank}(C|_{\ker\widehat L})\le9.
\]
So \(\hat s\le2\), and equality forces the core to vanish on the seven-dimensional joint kernel. This is an additional condition on the remaining \(s\le1\) cases, not substitution of a saturated original graph.

## Consequence when both original mismatches are zero

At total core rank two the middle core is zero, and the six probes must carry the one allowed cross escape. If it is outer, middle compatibility fixes \(Z\); the two fixed injective outer maps give raw outer residual rank at least two by the previous no-zero-escape argument. If it is middle, the middle raw mismatch has rank one. The outer raw mismatch cannot vanish: relative to the fixed zero-middle-escape value of \(Z\), both channel blocks change only in the same single output line. If both vanished, the horizontal join of the original blocks would have image in that line. Instead that join is \(P^\dagger[A,B]\), of rank three since \([A,B]\) spans six dimensions. In either orientation \(\hat s\ge2\), hence \(\hat s=2\).

If the rank-two core were semidefinite, vanishing on \(\ker\widehat L\) would imply \(\ker\widehat L\subseteq\ker C\). Both have dimension seven, so they would coincide. This would leave no cross escape against the square radical, contrary to the earlier forced-escape result. Therefore the core is mixed. The rank of the \(22\)-square is exactly nine, with indices \((11-3p,7-3n)\) for \(\operatorname{inertia}(J)=(p,n)\). Any further columns have to extend this square without adding rank.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_probe_square.py) · [Receipt and literal bottom coefficients](p05_doublet_carrier_rank3_probe_square-20261202.json).
