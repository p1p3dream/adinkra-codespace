# P05: Exact exclusion of the remaining rank-two outer-core branch

The forced-\(TN\), middle-zero branch with a rank-one outer core is **inconsistent on both tensor sides**, for any rank-two signature of \(H_{33}\). Combined with the earlier outer-zero obstruction, this closes **all rank-two \(H_{33}\)** for the fixed \(W\) returns and the \(c=0\) rank-nine tensor caps. The surviving rank range there is necessarily \(3\ldots7\). This is not a roster-wide exclusion, a higher-rank result, or a result about other \(W\) returns.

## Normalize the rank-one outer direction

The square-cap argument forces the same \(TN\) graph, and the core splits into the outer \(4\times4\) and middle \(2\times2\) blocks. In this branch write the outer core as \(\epsilon qq^\dagger\) with \(q=(q_0,q_2)\) and \(\epsilon=\pm1\); the middle core is zero. The literal chiral-free cross sums give
\[
 P^\dagger T_j=q_a e_\ell-P^\dagger A_j P W ,
\]
with both parity targets, the same physical invisible \(W\), and \(j=(\ell,a)\). After compression, the already checked identities give \(P^\dagger A_jP=\lambda_j H+\text{a term in }\operatorname{im}[q_0,q_2]\), where \(H=J^{-1}/4\) for any nonsingular Hermitian rank-two signature form \(J\).

The six-column \(\lambda\)-annihilator is nonsingular on each side. Taking its equation modulo \(\operatorname{im}[q_0,q_2]\) shows that \(\operatorname{im}P^\dagger\) is contained in that image. Since \(P\) has rank two, \([q_0,q_2]\) is invertible. A common factor-basis change therefore normalizes the two columns to \(e_0,e_1\). This does not assume \(W\) invertible.

## Use the full middle annihilation

The checker independently reconstructs the prior graph solution from the literal transfer and spectator traces. The additional chiral-free middle equation comes from paired columns \((1,3)\): sum on \((1,3)\), subtract the first from the second on \((3,1)\). Both parity columns are used. Its exact coefficient is \(R_1V_m=iG_{11}\) on both sides. Since the middle core vanishes, \(P^\dagger G_{11}P=2H\), and the middle equation gives
\[
 P^\dagger T_m=-2i H W .
\]
Now set \(\widehat T_j=T_j-(\lambda_j/(2i))T_m\). In the normalized basis, the residual \(P^\dagger A_jP-\lambda_jH\) is supported in the one row of \(q_a\), and the nonzero row vector agrees between the two outer channels for each pair \(\ell\). Explicitly the vectors after removing the common \(\epsilon\) factor are \((1,-1)\), \(i(1,1)\) on the left, and \((-1,1)\), \(i(1,1)\) on the right. Thus the same \(W\) and the same \(e_\ell\) on both channels require the zero off-rows and equality of the two remaining rows.

Writing the rows of \(P^\dagger\) as \(p_0^\dagger,p_1^\dagger\), the exact equations for each of the two canceled pairs are
\[
 p_1^\dagger\widehat T_{\ell 0}=0,\qquad
 p_0^\dagger\widehat T_{\ell 2}=0,\qquad
 p_0^\dagger\widehat T_{\ell 0}
    -p_1^\dagger\widehat T_{\ell 2}=0.
\]
Each equation carries two parity columns. Their \(12\times12\) coefficient matrix has the same nonzero exact determinant on both tensor sides:
\[
 -24772821522357918522847742017740416475680362
 \,/\,29602286147658851823376884513049458139209375 .
\]
Hence \(P=0\), a contradiction. The paired literal middle equation and channel-row comparison are essential here; the argument does not reuse any outer-zero invisible-rank assumption. No root, bottom equation, tilt or full-field solve was run.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_outer_rankone_no.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_outer_rankone_no-20261202.json) · [Both literal annihilators and inverses](p05_doublet_carrier_spin4_complement_outer_rankone_no_matrix-20261202.json).
