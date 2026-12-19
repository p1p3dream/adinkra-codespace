# Simultaneous fixed-pair momentum quotient block

**Result.** All 91 two-complement target coefficients are exact for the radical sextuple \((0,1,2,3,4,5)\); twelve are nonzero. The 42 top equations, the old beta equation and five representatives of the new block have a common characteristic-zero preimage, certified by a 48-row unit minor. A universal Cartan identity removes one further representative. One equation remains for the simultaneous lift; bounded gauge tests did not decide it.

## Target and signs

Keep \(a=e_{16}+i e_{18}\), \(v=e_{20}\), \(m=\theta^{16}+i\theta^{18}\), \(n=\theta^{16}\), and \(M_k=-m\wedge\). In \(\Lambda/(m)\), \(\iota_a n=1\) and \(\iota_a\) kills the other 14 active labels. Writing \([P_6B_8]_m=n\wedge B_1+B_0\), the theta-seven top equation fixes \(B_1=-[P_6(\Theta y_6)]_m\). We test \(B_0\), retaining the whole top fibre.

Using the [promotion](p05_full32_metric_d9_momentum_promotion-20261203.md), let \(E=m\wedge F\). For a quotient word \(b\) without either momentum label, read both \(E[b\cup16]\) and \(E[b\cup18]\). Multiply by the respective exterior insertion signs and by \(1,-i\), respectively. Both give \(F[b]\) because the quotient is obtained by \(\theta^{18}=i\theta^{16}\). The original sextuple \((0,1,2,4,5,6)\) gave zero on all 91 rows. The selected sextuple \((0,1,2,3,4,5)\) has a nonzero first read on active pair \((17,20)\); all 91 reads then completed. The finite source uses all six paths and the same 15-term \(C_{10}\), with \(-\Theta\) reinserted on both terms after the archived stripped contraction. Each of the 182 raw reads is on new momentum support. The selected block took 17.48 s and 1,191,690,240 bytes peak RSS, with 275,316,284 source cofactor contributions.

The archived signed stabilizer gives 64 elements setwise on this sextuple. There are 79 forced-zero pairs and seven representatives covering the remaining twelve pairs. For \(g a=c a\) and \(g v=s_v v\), the coefficient transport includes \(c^{-3}s_v=c s_v\) and the literal exterior sign. Both the prescribed quotient and the allowed \(B_8\) evaluation obey this law. The seven representatives in order are
\[
(17,20),(17,22),(19,20),(19,22),(24,29),(24,31),(26,29).
\]
In these coordinates the exact target in the raw scale is
\[
(A,iA,iA,-A,C,iC,iC),
\qquad A=15634459/2079000,\qquad C=1406753/1039500.
\]
The separate old beta target is zero.

## Coupled preimage and remaining condition

Prefix the seven representatives by the old beta, so their eight coordinates are \(b_0,\ldots,b_7\). For every genuine allowed \(B_8\),
\[
D_1(b)=b_4-b_1-i(b_2+b_3)=0.
\]
This is a characteristic-zero weight exclusion, not a rank inference from residues. On the literal integral Gaussian torus eigenbasis, the displayed left covector has 1,024 monomials in 180 weights and the fixed cubic lambda/spectator input has 16 monomials in 16 weights. The sets are disjoint. All four allowed polarizations have weight zero, so they cannot supply a missing weight. The full target obeys the same identity.

For the genuine top-kernel columns, retain the old explicit scalar and apply \(q_0h_\pm\) to the normalized archived scalar \(B_8\) intertwiners, where \(h_\pm=\theta^T(1\pm\Gamma_0\Gamma_1)\partial_\lambda/2\). The derivative is taken on the upstairs trace-free representative. These operators applied to a scalar produce only allowed scalar and bivector components with the specified boost; \(q_0^2=0\) makes every column zero on the whole theta-seven top. The sparse contraction inserts \(a\) for \(q_0\) and separately inserts each allowed coordinate for \(h_\pm\), differentiating the symmetric cubic at \((a,a,e_j)\) with factor three. Both boost panels are retained. Tensor tests instead use the scalar operator \(h_++h_-\) and retain the full tensor until contraction with its fixed polarization.

Rows \((0,1,2,3,5,6)\) have a unit minor **15196 mod 65521** on six such top-kernel columns. In order, they are the old explicit scalar; scalar \(22222\) with \(h_+\) and \(h_-\); scalar \(22211\) with \(h_+\); and the two left copies of scalar \(22111\) with \(h_+\) and right copy zero. The block triangular join to the sealed top square has determinant \(8949\cdot15196=32929\bmod65521\). Thus, over \(\mathbb Q(i)\), any exact top solution can be corrected by this six-column square to fit those six rows simultaneously, with \(A_6\) and all top equations unchanged. This applies to the literal target after restoring the top diagonal term. It fits beta, five of the seven representatives, and the sixth by \(D_1\). No top column on a new row needs to be assumed zero.

What is not certified is the single remaining augmented condition
\[
D_2(B_8-F)=0,\qquad D_2(b)=b_6+b_7-2i b_5.
\]
The target has \(D_2(F)=0\) exactly. The displayed completed gauge columns give zero on \(D_2\) only as a **residue** check; the contracted Weyl \(40000\) gauge also gives zero at that prime. Neither implies that \(D_2\) vanishes on the full kernel or on a particular top solution. Reducing the derivative packets to this one row left 966 packets. The projected two-form \(33100\) read hit the existing combined move cap in the exterior descent, and symmetric-traceless \(22100\) gave zero on its first three right copies before the fourth reached 15,000,001 combined moves. This is the measured blocker, not a rank-only exclusion. One can next read \(D_2\) on the actual exact top lift and/or find a genuine gauge with nonzero \(D_2\). There is no assertion for another sextuple, another \((a,v)\), or higher theta degrees.

[Arithmetic audit](p05_full32_metric_d9_momentum_block-20261203.json) · [Inputs, batch receipts and cap logs](p05_full32_metric_d9_momentum_block-20261203-input.tgz) · [Read driver](../../../scripts/offshell11/p05_full32_metric_d9_momentum_block.py) · [Read-only audit](../../../scripts/offshell11/p05_full32_metric_d9_momentum_block_audit.py).
