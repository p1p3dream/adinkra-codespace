# P05: free the antisymmetric form returns in the dual-auxiliary test

This test keeps the [same active charge-times-form Euler carrier](p05_doublet_uncontracted_euler_first_bracket-20261202.md), actual old gauges and old arrows, and the saved Hermitian common Gram. The previously excluded ordered prescription is not imposed. The form mixed equation fixes only the symmetric part of the slotwise returns. The problem below is linear in the remaining antisymmetric part, not a Gram search.

## Eliminate the Ward-linked return

At pure time let \(V_i\) be the evaluations of the complete 278-dimensional metric-only tuple space, and \(G\) the saved Hermitian matrix. Use the earlier nondegenerate even pairing
\[
 H=\begin{pmatrix}G&I\\I&0\end{pmatrix},\qquad D_i=\binom{V_i}{0}.
\]
Use the same algebraic odd active/dual evaluation pairing. On form inputs \(F_k^U\), the most general mixed choice has
\[
 \Psi_{ik}=P_iE_k|_U=-D_iF_k^U+A_{ik},\qquad A_{ik}=-A_{ki}.
\]
Put corrections in the second factor of the already specified \(H\) enlargement, \(A_{ik}=\binom{0}{C_{ik}}\). Then \(C_{ik}=-C_{ki}\) and each \(C_{ik}\) has shape \(278\times32\). The form Euler image admits the earlier constant chart left inverse at \(e_0\); applying it independently to these slots realizes the displayed \(\Psi_{ik}\) with no momentum-dependent inverse. One may set the return to zero on a complement of that image.

For the leading old-fermion to dual-auxiliary block, write
\[
 Y_{ik}=-G V_iF_k^U+C_{ik}.
\]
Conjugating the opposite-sign Ward-linked block and taking the transpose gives \(V_j^\dagger Y_{ik}+V_i^\dagger Y_{jk}=0\). For a diagonal omit the common factor two. The old odd equations already bind
\[
 T_{ii}=V_i^\dagger G V_i=-K(4I-F_iB_i),\qquad
 T_{ij}=V_i^\dagger G V_j+V_j^\dagger G V_i=K(F_iB_j+F_jB_i)\quad(i<j).
\]
Thus the unknown antisymmetric slots satisfy \(V_i^\dagger C_{ik}=T_{ii}F_k^U\) on diagonals and
\[
 V_j^\dagger C_{ik}+V_i^\dagger C_{jk}=T_{ij}F_k^U
\]
on polarized pairs. The same coefficient matrix serves all 32 form columns. This derivation uses the conjugate opposite signed tuple basis and the old paired metric/form/fermion scales \(1/2,1,-2\).

## Exact solve

There is a single antisymmetric correction table that satisfies all eight dual diagonal squares while keeping all symmetric mixed sums. The saved Gram and \(D_i\) are unchanged. The table has 14,592 nonzero coefficients; exact substitution checks every one of the 163,840 diagonal scalar cells. The finite-field diagonal constraint rank is 3,440 in both split embeddings at both 65521 and 65537.

A single 33,574-entry correction table also solves all eight diagonal and 28 polarized old-fermion-to-dual-auxiliary blocks simultaneously. Both primes and both split embeddings give rank 6,694 for this full linear system. The reconstructed coefficients over \(\mathbf Q(i)\) satisfy all 288 paired block checks, i.e. 737,280 scalar cells by exact substitution. With the return extended by \(L\), each raw dual slot output is the transpose of \(L\) on the opposite sign times the corresponding zero block, so this is not merely a rank test or a cancellation on a selected detector. The ordered \(-8\) failure is removed along with the other equations in this block. The saved-witness checker can verify the table without a sparse solve.

Diagonal receipt SHA-256: `7932243747a26dfbca6cad363fc2a82872e0e200defd55538643f49cb023ef7d`. Full receipt SHA-256: `8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48`.

## Scope

These tests concern only the first old-fermion to dual-auxiliary block of the fixed untilted carrier. The form-input returns are constructed at \(e_0\), not as a successful all-momentum or finite-tilt completion. No new field roster or Gram fit was attempted. Other odd and even mixed blocks and the auxiliary translation equations are not settled here.

[Checker](../../../scripts/offshell11/p05_doublet_uncontracted_euler_dual_solve.py), [streaming linear solver](../../../scripts/offshell11/p05_doublet_uncontracted_euler_dual_sparse.cpp), [diagonal correction](p05_doublet_uncontracted_euler_dual_diagonal-20261202.json), [polarized test](p05_doublet_uncontracted_euler_dual_full-20261202.json).
