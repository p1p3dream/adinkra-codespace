# P05: The left tensor excludes the entire current two-plane family

No member of the swap-even, rank-two PSD construction with visible factor in the archived \(TN\) graph and zero outer core satisfies the left tensor cross equations. This includes all three positive-plane charts and all ranks of the physical invisible factor. The proof needs neither the right tensor, the middle rows, the chiral rank bounds, nor a numerical search.

Let \(P\) be the shared six-by-two plane matrix, \(W\) the two-by-two matrix of invisible coefficients on the left, and \(A=P^\dagger G_{00}P\). Add the paired column slots \((0,5)\) and \((2,4)\) separately. On the outer eight coordinates each sum cancels the chiral terms exactly. Write the remaining two base and invisible maps as \(B_l,V_l\). For each pair and each outer charge channel, in order \((1,0),(1,2),(2,0),(2,2)\), set \(T_j=R_a B_l\) and \(H_j=R_a V_l\), where \(R_a=F_a^\dagger S_{\rm top}^{-1}\) acts before compression by \(P\). The four necessary equations read
\[
 P^\dagger T_j + P^\dagger H_j P W=0.
\]
Exact reduction gives \(H_j-\lambda_jG_{00}\) in the span of \(G_{00}-G_{22},G_{02},G_{02}^\dagger\), for \(\lambda=(-1,1,-i,-i)\). All three forms vanish on compression by an admissible plane on this branch. Consequently \(P^\dagger T_j=-\lambda_j A W\). Eliminate the same \(AW\) without taking an inverse. Using zero-based indices for the four equations gives
\[
 P^\dagger M=0,\qquad
 M=[\lambda_0 T_1-\lambda_1 T_0,\ \lambda_0 T_2-\lambda_2 T_0,\ \lambda_0 T_3-\lambda_3 T_0].
\]
The exact determinant of this six-by-six matrix is
\[
 -162673272991225835201014171/432606796171211501603352000.
\]
Thus \(P=0\), contradicting the required two-plane. The determinant-zero regions of the plane atlas are not exceptions to this argument.

**Scope:** This excludes the specified graph and outer-zero core branch, not arbitrary rank-two Gram matrices, other graph or core choices, the full roster, or off-shell closure in general.

[Exact checker](../../../scripts/offshell11/p05_six_graph_family_obstruction.py) · [Coefficient identities and determinant](six-graph-family-obstruction-20261202.json)
