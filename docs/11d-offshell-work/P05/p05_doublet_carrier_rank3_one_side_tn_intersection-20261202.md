# P05: The rank-one side of a mixed mismatch pair cannot have zero restricted core

At rank three for the fixed \(c=0\) returns, the \(t=0\) branch on the rank-one side of **both** \((0,1)\) and \((1,0)\) is excluded. The new obstruction also constrains \((1,1)\): any viable plane with a rank-one side can meet the common \(TN\) graph kernel in dimension at most one.

## A two-plane in \(TN\) needs at least two probe directions

Restrict the row readouts to any visible two-plane in \(TN\), with resulting \(Q\) of rank two on the six \(TN\) coordinates. The literal middle/outer probe split still holds; no metric enters after invisible cancellation. If their combined raw probe rank were at most one, either the middle rank is one and the outer rank zero, or the middle rank is zero and the outer rank at most one.

* In the first case the invisible deviation from \(Z_0\) has rank one. Vanishing of the entire outer raw probe block would force both \(QA\) and \(QB\) to have images inside that common one-dimensional output span. But \([A,B]\) spans six dimensions, so \([QA,QB]\) has rank two.
* In the second case the invisible rows are fixed at \(Z_0\), and the stacked outer block is \((QA;QB)\). Rank at most one would give a three-dimensional or larger common kernel \(W\) in its four-column domain. Both \(A(W)\) and \(B(W)\) lie in the four-plane \(\ker Q\). If \(\dim W=3\), their intersection has dimension at least two and hence equals \(\operatorname{im}A\cap\operatorname{im}B\). Then \(W\) contains both of that intersection's preimage two-planes. Their join is invertible, contradiction. If \(\dim W=4\), the images already span six dimensions, also impossible.

Thus the two-plane must consume at least two probe directions on either tensor.

## Apply the actual rank-one graph and the shared cap

On an original rank-one side, the augmented \(22\)-square mismatch has rank at most two by the common rank cap. Its row span projects to a line in the original graph columns, so its subspace with zero in those columns has dimension at most one. Any rows from a visible two-plane in \(TN\), in all three channels, belong to this subspace. The proven two-probe floor is a contradiction.

In \((0,1)\) and \((1,0)\) the common middle graph is zero, and the coframe gives at most one physical line in each outer slot. If their source covectors are dependent, including a vanishing slot, the visible three-plane contains a two-plane in \(TN\). This is now excluded at **every** core rank. However, the previous exact \(t=0\) calculation on the rank-one side forbids independent nonzero source covectors. Together those two results close \(t=0\) in both orientations, including both projective patches and all shared metric signatures. Neither result assumes the zero-side core or cross conditions pass.

The \(t=1,2\) mixed-mismatch branches and the remaining \((1,1)\) charts are not decided.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_one_side_tn_intersection.py) · [Receipt and preimage joins](p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.json).
