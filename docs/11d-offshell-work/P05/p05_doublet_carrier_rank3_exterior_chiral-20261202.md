# P05: The fixed exterior pair exposes the chiral rank cap

For a saturated rank-three tensor square at \(c=0\), the literal exterior pair has fixed inertia \((1,1)\). Trace alone permits every cross block to that pair. Enforcing the chiral **rank-four cap** changes the result: a generic rank-four off-diagonal chiral block determined by those columns cannot admit any trace-free rank-four lift. The same test is certified on both tensor sides. This excludes a stratum of the exterior coordinates, not the whole rank-three mismatch case.

## Literal cross coordinates and Schur test

The exterior pairs are adapted rows \(12,13\) and \(28,29\), respectively. Their principal block \(D_{\rm ext}\) has determinant \(-22089458289532894969856/54185534244957\). Its only transfers are the four cells of a forbidden block, set to zero. Its cross block \(B_{\rm ext}\) against the \(16\)-square is independent of \(H_{33}\) and of the opposite chiral block. The correction \(B_{\rm ext}-B_{\rm ext}^0\) depends only on the \(4\times8\) off-diagonal \(X\) of the \(12\times12\) chiral block. The exact real map \(X\mapsto B_{\rm ext}-B_{\rm ext}^0\) is an invertible \(64\times64\) matrix. The trace has no coefficients on \(X\). Also, the other twelve cross columns' chiral contribution is a fixed linear map of \(B_{\rm ext}-B_{\rm ext}^0\); its real rank is 64. They are not independently adjustable.

Write the saturated square \(A=PDP^\dagger\) with \(P\) of full column rank nine and \(D\) invertible Hermitian. The seven exterior cross equations for each column amount to \(B_{\rm ext}=P R\), with \(R\in\mathbb C^{9\times2}\). The exact \(2\times2\) Schur condition is \(R^\dagger D^{-1}R=D_{\rm ext}\). In isolation this is always achievable in the trace-only relaxation for each of the three remaining square signatures: \(D^{-1}\) has both signs, so its corresponding two directions can represent \(D_{\rm ext}\) by congruence. This is not a chiral rank-four or joint cross pass.

For fixed \(U,J\) satisfying the saturated square equations, this parameterization leaves at most **48 real variables per side** in the full cross test: 36 in \(R\) and 12 in its two invisible rows. The other twelve columns give up to 168 real linear conditions via the seven null rows. The exterior Schur equation and the actual chiral rank test still have to be imposed on the same solution.

## Exact rank-four chiral gate

If \(X\) has rank four, any chiral lift of rank at most four,
\[
 H_{\rm ch}=\begin{pmatrix}A_{\rm ch}&X\\ X^\dagger&B_{\rm ch}\end{pmatrix},
\]
must have \(A_{\rm ch}\) invertible and \(B_{\rm ch}=X^\dagger G X\) for \(G=A_{\rm ch}^{-1}\). Indeed a rank-four Hermitian factorization has a square top factor, which is invertible because the off-diagonal has rank four. Conversely, an invertible Hermitian \(G\) with \(\operatorname{Tr}_{\rm sp}(X^\dagger G X)=0\) gives such a lift with \(A_{\rm ch}=G^{-1}\), and the lift has the inertia of \(G\).

In the literal archived order the spectator trace is one quarter of the sum of the two \(4\times4\) slice compressions. Write \(X=(X_0,X_1)\) in that order. The resulting real-linear gate on \(\operatorname{Herm}_4\) is
\[
 X_0^\dagger G X_0 + X_1^\dagger G X_1 = 0.
\]
Its real \(16\times16\) coefficient matrix must be singular and its kernel must contain a nonsingular form with the allowed signature. The determinant is not identically zero: \(X_0=I_4,\ X_1=0\) has exact operator rank 16. Conversely, an explicit balanced control \(X_0=I_4,\ X_1=\operatorname{diag}(1,1,-1,-1)\) has operator rank eight and admits \(G=\begin{pmatrix}0&I_2\\I_2&0\end{pmatrix}\). The checker verifies its actual rank-four lift and literal trace. Neither control claims to solve the tensor equations. Cross blocks of rank below four require a different completion condition.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_exterior_chiral.py) · [Receipt](p05_doublet_carrier_rank3_exterior_chiral-20261202.json) · [Cross transfer and controls](p05_doublet_carrier_rank3_exterior_chiral_matrix-20261202.json).
