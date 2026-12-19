# Scalar and spinor single-charge compatibility on all four slots

All individual radical charges lift to the scalar and its new spinor on the pinned momentum line, up to explicit homotopy of the presentation map. The symmetric return is verified on the entire symmetric charge tensor, not only on its scalar trace. The scalar-input pair defect vanishes on both slots for all pairs. The spinor-input pair defect is a separate test.

## Symmetric return, including the trace-free terms

Bind the saved \(t_s,\omega_s,p\) and cleanup \(a\). The literal polynomial identities are \(\delta p_j=da_j-R_jt_s\), \(dp_j=\delta\chi_j\), \(\chi_j=R_j\omega_s\). In the pinned convention \(\{R_i,R_j\}=2\delta h_{ij}\). With symmetrization normalized by one half the checker verifies
\[
 R_{(i}\chi_{j)}-\delta h_{ij}\omega_s=0,qquad
 d b_{(ij)}=R_{(i}p_{j)}+h_{ij}t_s.
\]
These are full symmetric-tensor identities in 136 coefficient slots. The \(1+9+126\) decomposition is checked by character, so both trace-free components are included. Every monomial in \(a\) already has all sixteen radical exterior factors, and the literal leading wedge action vanishes. Consequently
\[
 b_{(ij)}=-R_{(i}a_{j)}/\delta=-R_{1,(i}a_{j)}
\]
is regular. The symmetric field homotopy can be chosen zero.

## The four single-charge homotopies

For the free slots set \(ds_s=\delta^2e_s\), \(ds_{\chi j}=\delta e_{\chi j}\); the presentation map \(f\) sends them to \(t_s,\omega_s,p_j,\chi_j\), respectively. The relative charge \(Q_i\) sends \(e_s\) to \(e_{\chi i}\), \(e_{\chi j}\) to \(\delta h_{ij}e_s\), \(s_s\) to \(-\delta s_{\chi i}\), and \(s_{\chi j}\) to \(-h_{ij}s_s\). These signs give \(dQ_i+Q_id=0\).

The symmetric identities above combine with the already verified [antisymmetric trait identities](p05_full32_cartan_scalar_second_radical_trait-20261203.md). They give \(R_i f-fQ_i=dH_i-H_i d\) with
\[
 H_i(e_s)=0,\quad H_i(s_s)=a_i,\quad
 H_i(e_{\chi j})=q_{[ij]},\quad
 H_i(s_{\chi j})=b_{[ij]}+b_{(ij)} .
\]
The 36 and 84 certificates are bound by their sealed receipt, not replayed.

## First pair-coherence test

On the scalar slots the relative bracket is strict and its first bracket homotopy \(K\) can be zero there. The second defect on \(e_s\) is \(q_{[ij]}+q_{[ji]}=0\). On \(s_s\) it is \(-2(R_{(i}a_{j)}+\delta b_{(ij)})=0\), checked coefficientwise. Thus \(J=0\) works on both scalar slots for all symmetric pairs.

This does not decide pair coherence on the spinor slots. There the relative bracket defect has coefficient \(L_{ij}(u_k)=h_{jk}u_i+h_{ik}u_j-2h_{ij}u_k\), whose unaveraged scalar contraction is \(-30\operatorname{Id}\). No strict closure or Lorentz descent is inferred.

[Exact receipt](p05_full32_cartan_scalar_spinor_charge_gate-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_scalar_spinor_charge_gate.py).
