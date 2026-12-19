# All spinor-input charge pairs admit a second homotopy

On the pinned momentum line, the fixed new scalar/spinor presentation passes pair coherence on both spinor slots in all of \(\operatorname{Sym}^2(16)=1+9+126\). This combines with the previously verified scalar-input pairs. It is coherence up to second homotopy, not a strict relative bracket.

Use \(K_{ij}e_k=h_{jk}s_i+h_{ik}s_j-2h_{ij}s_k\), zero on the other slots. Its ordered scalar contraction is \(-30\operatorname{Id}\) between the spinor field and parameter. With the sealed first homotopies define
\[
 O_{ij}= fK_{ij}-R_iH_j-R_jH_i+H_iQ_j+H_jQ_i.
\]
The first-homotopy identities and relative bracket imply \(dO+Od=0\).

The checker binds the actual \(a\) and \(b_{ij}\) by the previously certified coefficients and hashes. It evaluates the literal \(O(s_k)=O_0+\delta O_1\) for the full symmetric tensor and all sixteen input spinors. The two coefficients have 2,880 and 125,376 nonzero evaluated entries. At count zero, \(O_0\) is linear in active \(\lambda\) only. The coefficient at each active label is recovered by compact transport, with all simple-root identities checked on all sixteen labels.

For the opposite active pair \((8,7)\), with bracket \(-2\), form
\[
 g=\frac{D_7(O_0)_8+D_8(O_0)_7}{-2}.
\]
The checker verifies every actual coefficient \(D_jg=(O_0)_j\), not just the two used to obtain \(g\). It also verifies every compact generator on this ghost-zero witness. The primitive has 5,760 entries and trace zero, consistent with the separate [scalar contraction argument](p05_full32_cartan_scalar_spinor_pair_trace-20261203.md).

Set \(J(s_k)=g\), \(J(e_k)=Dg-O_1\). The latter has 131,136 evaluated entries. The parameter identity \(dJ(s_k)-\delta J(e_k)=O(s_k)\) is verified in coefficients zero and one. The field identity \(dJ(e_k)=O(e_k)\) follows exactly by cancellation of \(\delta\) in the torsion-free coefficient module, using \(dO(s_k)=-\delta O(e_k)\). No null-only result, new choice of first homotopy, or separate fit per channel was used.

[Receipt](p05_full32_cartan_scalar_spinor_pair_coherence-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_scalar_spinor_pair_coherence.py).
