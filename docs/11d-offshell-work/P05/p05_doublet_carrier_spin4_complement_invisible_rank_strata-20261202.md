# P05: Exact exclusion of rank-deficient physical invisible pairs

**Each physical \(2\times2\) invisible factor must be invertible** in any solution on the admissible common-core planes. This excludes invisible rank zero and one on either tensor side, including the unresolved determinant-zero regions of the earlier atlas. The proof does not sample a plane or divide by a chiral minor. Full-rank invisible pairs and the later equations remain open.

## Homogeneous and inhomogeneous chiral coordinates

Use the verified paired-column representation \(Z_p=Z_{0p}+A c_p+B P\overline{v_p}^{\mathsf T}\), with one coefficient matrix for both parity targets. The checker partitions the eight complex chiral coordinates into homogeneous \(0,3,4,7\) and inhomogeneous \(1,2,5,6\), in zero-based order.

On the outer eight rows the physical column pairs \(2/3,6/7,12/13\) use only the homogeneous coordinates and have zero baseline and invisible term. The other four pairs use only the inhomogeneous coordinates. On the middle six rows the checker verifies the corresponding swapped support: wherever the homogeneous coordinates occur, there is again no baseline or invisible term. Thus the homogeneous system decouples and the zero homogeneous vector is always available for this gate. Homogeneous freedom can still matter for later constraints, so it is not erased from the source parameter space.

For the four inhomogeneous pairs, the exact column combinations \((0,5)\) and \((2,4)\) cancel chiral coefficients identically: add the two columns on \((1,3)\), subtract the first from the second on \((3,1)\). Denote the resulting top-row invisible and two-target matrices by \(V_1,V_2\) and \(B_1,B_2\). All four augmented \(8\times8\) matrices \([V_\ell,B_\ell]\) have rank eight.

## Exact rank-deficient exclusion on both projective patches

Use \(W=[\overline{v_{\rm even}}^{\mathsf T},\overline{v_{\rm odd}}^{\mathsf T}]\) for the physical \(2\times2\) invisible factor in the paired equations. Put
\[
 Q(P)=\begin{bmatrix}P^\dagger F_0^\dagger S_{\rm top}^{-1}\\
                       P^\dagger F_2^\dagger S_{\rm top}^{-1}\end{bmatrix},
 \qquad F_a=(K_a TN)|_{\rm top8}.
\]
The two chiral-free equations are \(Q(P)(V_\ell P W+B_\ell)=0\). If \(Ww=0\) for a nonzero parity vector \(w\), these imply \(P^\dagger M(w)=0\), where the four columns of \(M(w)\) are \(F_a^\dagger S_{\rm top}^{-1}B_\ell w\) for both outer channels and both canceled pairs.

For each tensor side, the literal \(6\times4\) pencil \(M(w)\) has rank four for every complex projective \(w\). In the finite patch \(w=(1,t)\) this follows from a stored exact Bézout identity for its \(4\times4\) minors. The infinity patch \(w=(0,1)\) has rank four directly. Thus there is no omitted rank-drop branch in this elimination.

The common plane would have to be the two-dimensional \(\ker M(w)^\dagger\). Its polynomial spanning matrix is constructed by complementary exterior minors, with no travel through a numerical pivot. The three necessary outer Gram identities on this plane are vanishing of the compressions of \(G_{00}-G_{22}\), \(G_{02}\), and \(G_{02}^\dagger\). The resulting coefficient map has exact rank **25** on the 25 bidegree coordinates \(t^i\bar t^j\), \(0\le i,j\le4\). Stored linear combinations isolate the constant monomial in the finite patch and the leading bidegree monomial in the infinity patch. They rule out both patches over exact arithmetic. The proof does not even need the positive inequalities once these outer core equalities are imposed.

The same argument proves that \(\mathcal D(P)=[Q(P)B_1;Q(P)B_2]\) is injective for every admissible core plane: any kernel vector of this target matrix gives the same excluded pencil.

## Remaining full-rank branch

For invertible \(W\) set \(X=W^{-1}\). The two canceled equations give the exact conditional elimination
\[
 \mathcal D(P)X=-[Q(P)V_1P;\ Q(P)V_2P].
\]
There is at most one \(X\) on any fixed admissible plane. The residual consistency and \(\det X\ne0\) still have to be imposed. Afterwards the four inhomogeneous chiral variables per parity enter linearly, including the middle equations. Their ranks \(0,\ldots,4\) remain separate strata; none has been divided away. No full-rank invisible witness, unrestricted chart exclusion, or bottom test is asserted.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_invisible_rank_strata.py) · [Receipt](p05_doublet_carrier_spin4_complement_invisible_rank_strata-20261202.json) · [Bézout and monomial certificates](p05_doublet_carrier_spin4_complement_invisible_rank_strata_matrix-20261202.json).
