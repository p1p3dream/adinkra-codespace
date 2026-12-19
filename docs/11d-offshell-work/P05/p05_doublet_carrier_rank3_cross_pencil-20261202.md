# P05: Exact cross-column pencils at rank-three graph saturation

For the fixed \(c=0\) returns, suppose a literal \(16\times16\) tensor square has mismatch rank \(s=2\) and meets its cap of nine. The full tensor cap then requires the other 14 columns on those rows to lie in the square's image. This gives an exact obstruction not contained in the earlier square equations:

**On each saturated side, the stacked graph maps \([Q_0;Q_1;Q_2]U\) must have column rank three.** Thus a genuine rank-three visible plane containing a nonzero direction killed by all three of that side's graph maps cannot extend, even if the concatenated mismatch \([Q_0U,Q_1U,Q_2U]\) has rank two. This condition and the derived pencils apply to the two remaining mixed signatures and the positive signature. Neither \(TN\) nor swap parity is assumed.

## Literal cross transfer

Write \(V=[K_0U,K_1U,K_2U]\), \(L=[Q_0U,Q_1U,Q_2U]\), \(M=\operatorname{diag}(4J,2J,4J)\), and \(C=M^{-1}-V^\dagger S_0^{-1}V\). The graph-subtracted square has baseline \(\operatorname{diag}(S_0,0)\) and update \(-F M F^\dagger\), \(F=[V;-L]\). Let \(N\) span \(\ker L\) and choose any right inverse \(W\) of \(L\). Saturation gives \(N^\dagger CN=0\). A basis of the square kernel is
\[
 B_*=\begin{pmatrix}-S_0^{-1}VN\\W^\dagger CN\end{pmatrix},\qquad
 B_*^\dagger F=-N^\dagger M^{-1}.
\]
The second equality uses \(N^\dagger C(I-WL)=0\). It removes the inverse graph chart from the invisible contribution.

The checker verifies six complex column combinations on each side on which the entire high chiral transfer vanishes. Their baseline has zero lower rows after subtracting the graph. For each of the two invisible rows that appear on that side, **the whole mixed visible-invisible transfer**, not just its restriction to these six probes, factors through the same three literal square channels \([K_a;Z_a]\). The only orientation is \(H_{33}[\mathrm{vis},b]=UJz_b^\dagger\). In the kernel pairing \(J\) cancels against \(M^{-1}\), leaving just the weights \(1/4,1/2,1/4\) against the rows \(z_b^\dagger\).

## Eliminate the invisible rows

On the six probes, annihilation by \(B_*^\dagger\) says the resulting \(9\times6\) array is in \(\operatorname{im}L^\dagger\). Denote its \(2\times6\) multiplier by \(Y\). The invisible term uses a fixed \(2\times18\) coefficient array of rank two after horizontally grouping the three six-column blocks. Multiplying by a basis \(E\) of its right kernel gives
\[
 U^\dagger\big[T_0-\Delta\,\operatorname{diag}(Y,Y,Y)E\big]=0,
 \qquad
 \Delta=[Q_0^\dagger,Q_1^\dagger,Q_2^\dagger].
\]
The checker certifies \(T_0\) invertible \(16\times16\) on both sides. Therefore \(U^\dagger\Delta\) must have rank three. This establishes the obstruction without assuming any rank for the invisible rows.

Quotienting by \(\operatorname{im}\Delta\) leaves ten invariant rows, and on their kernel the eliminated cross equation is the rank-at-most-three test on an explicit \(6\times6\) affine pencil in the 12 complex entries of \(Y\). When **both** sides are saturated, a common \(U\) must annihilate the concatenation of the two pencils *before* their separate quotient reductions. The image of the joined graph adjoints has dimension ten. Its quotient gives six invariant rows and leaves an explicit \(10\times26\) affine pencil in the 24 complex entries of the two multipliers, which must have rank at most seven. The certificate stores both reduced pencils and their lifts from the literal transfer.

Neither pencil pass would prove the square-core equations, the other eight cross probes, the complementary square, or the chiral rank caps. The required pencil ranks have not been decided in the remaining unrestricted stratum, and no claim is made for \(s\le1\).

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_cross_pencil.py) · [Receipt](p05_doublet_carrier_rank3_cross_pencil-20261202.json) · [Pencil and transfer matrices](p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json).
