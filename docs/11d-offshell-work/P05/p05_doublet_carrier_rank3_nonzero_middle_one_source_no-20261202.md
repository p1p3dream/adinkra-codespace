# P05: A single source covector cannot carry the last rank-three graph

In the remaining \((1,1)\) chart with aligned lines and nonzero middle readout, **the three channel covectors of the original rank-one mismatch must span at least two source directions on each side**. A one-dimensional source span is excluded for every allowed restricted-core rank and metric signature. This is separate from the rank of the output mismatch, which is still one.

Suppose the three channel covectors on one side all lie in the line of the nonzero middle covector. The visible two-plane \(W\) over its kernel has zero original graph on that side. The \(22\)-square mismatch row space has dimension two and projects onto the old graph line, so the rows from \(W\) have only one probe direction \(y\). In the invisible-eliminated equation write
\[
 Q_W=[q_0,q_1,q_2]\operatorname{diag}(y,y,y)R,\qquad R=E T_0^{-1}.
\]
Here \(Q_W\) has rank two and \(Q_W\Delta=0\). Thus \(\operatorname{diag}(y,y,y)R\Delta\) must have rank at most one. The rank-one minors give exactly two possible finite projective lines. The checker derives these from the literal polynomial ideal: the first two coordinates vanish, \(y_5\ne0\), \(y_4/y_5\) has two pinned rational values, and the other coordinates are determined linearly. At \(y_5=0\) the ideal contains all five remaining coordinate squares. At either finite value the coefficient matrix on \((q_0,q_1,q_2)\) has rank one, so the rank-two space \(W\) is fixed exactly. Its actual partner mismatch on \(W\) has rank one; this is not a partner core pass.

On \(W\) all three channels lie in the selected side's original graph kernel. The restriction of that side's core to the resulting six-dimensional space has rank at most two. In both candidate planes the literal off-diagonal blocks \(C_{01},C_{21}\) have rank one while \(C_{02}=0\), since these blocks do not contain the metric. A rank-one Hermitian core is already impossible. If its rank is two, represent the form in a nondegenerate two-dimensional factor. The two outer endpoint images are nonzero and orthogonal, hence both are lines. Their self-blocks have the form \(a\,p_0p_0^\dagger,b\,p_2p_2^\dagger\), where \(p_0,p_2\) come from the two nonzero off-diagonal blocks.

The equal outer weights cancel the **same** inverse metric in the identity
\[
 C_{00}-C_{22}=G_{22}-G_{00}
             =a\,p_0p_0^\dagger-b\,p_2p_2^\dagger.
\]
On each literal plane the two coefficient columns are independent and give \(a<0,\ b<0\) exactly. Two independent orthogonal negative directions cannot occur in the \((1,1)\) core allowed at original rank-one mismatch by the augmented square bound. This eliminates both planes on either side, without separately fitting \(X\).

Source spans of dimension two and three in the aligned nonzero-middle chart remain open.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_nonzero_middle_one_source_no.py) · [Receipt and exact coefficients](p05_doublet_carrier_rank3_nonzero_middle_one_source_no-20261202.json).
