# P05: exact residual signature for a free first-factor lift

This is a new necessary test for the remaining constant active-to-dual equations, with the old-fermion-to-dual result held fixed. It uses the same saved \(C,G\) and does not solve again for either. Write \(Y_{ik}=GX_{ik}+C_{ik}\) and \(q_{ik}=U_{ik}-G^{-1}C_{ik}\), as in the [free-\(U\) reduction](p05_doublet_uncontracted_active_dual_free_U-20261202.md). Thus \(q_{ik}\) is antisymmetric, and the active-to-dual conditions compare \(q^\dagger Gq\) to the fixed pairing \(Y^\dagger G^{-1}Y\).

## A forced nondegenerate subspace

For the charge-0 diagonal, concatenate the seven form-slot images:
\[
 M=[Y_{01}\ \cdots\ Y_{07}],\qquad
 q_\star=[q_{01}\ \cdots\ q_{07}].
\]
The entire \(224\times224\) Gram of \(q_\star\) must equal \(A_\star=M^\dagger G^{-1}M\). There is no four-charge completion freedom on this block: every two edges share charge 0. The checker selects exact independent columns \(M_c\) of \(M\) over \(\mathbf Q(i)\). Rather than explicitly invert \(G\), it computes the inertia of \(G\) and of the Hermitian saddle matrix with blocks \(G,M_c;M_c^\dagger,0\). Its Schur complement is \(-M_c^\dagger G^{-1}M_c\). Exact integer Bareiss elimination is used after clearing a positive common denominator. Each division is verified and each congruence pivot sign is determined with no numerical tolerance.

| Hermitian matrix | Positive | Negative | Radical |
| --- | ---: | ---: | ---: |
| Saved \(G\) | 134 | 144 | 0 |
| Forced \(A_\star\) | 70 | 92 | 62 |

Every actual factor therefore contains a nondegenerate 162-dimensional subspace of signature \((70,92)\). Its orthogonal complement in the saved \(G\)-space has **dimension 116 and signature \((64,52)\)**. The 62 radical directions in the fixed star Gram can map only into a totally isotropic subspace of that complement, of dimension at most 52. Hence any actual solution has
\[
 \operatorname{rank} q_\star\le214,\qquad \dim\ker q_\star\ge10 .
\]
No injectivity of \(q_\star\) is assumed, so the ten relations alone are not a contradiction.

## Concrete residual problem

Choose any nondegenerate 162-coordinate restriction of the forced star Gram and eliminate it by congruence. The other 734 edge/form coordinates (672 nonstar plus the 62 residual star coordinates) must have a single Schur-complement Gram that can be represented in signature \((64,52)\). Its rank cap is 116, with the separate positive and negative index caps 64 and 52. The free entries must still be induced by the same alternating four-charge completion, not independently selected in the various squares. In a basis adapted to the 62 star radical directions, the residual block has top-left zero and a \(62\times672\) cross matrix. A cross rank \(r\) forces at least \(r\) positive and \(r\) negative directions, so this cross must have rank at most 52. Only the \(\binom73=35\) alternating charge slots containing charge 0 can change the cross. This is a smaller necessary rank-completion problem before the remaining nonstar equations.

This reduces the actual factorization test beyond the earlier unrestricted linear edge-Gram pass. It is not a free-\(U\) witness or a no-go: the constrained Schur completion remains undecided. No prior odd block, saved linear solve, roster, or other momentum was re-tested.

[Exact inertia checker](../../../scripts/offshell11/p05_doublet_uncontracted_active_dual_star.py) and [receipt](p05_doublet_uncontracted_active_dual_star-20261202.json).
