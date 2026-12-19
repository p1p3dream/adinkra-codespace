# No fixed-77 physical curvature on any exact-shell coefficient module

20 November 2026. Let \(B\) be **any central coefficient module with \(qB=0\), \(q=p^2\)**, over characteristic zero. For the fixed corrected 77-column frame family with arbitrary independent PBW scale, ordinary Einstein, the unchanged matter descendant, and both uncurled gravity laws modulo their actual gradient images force
\[
(\mathsf R,G_4,R_\psi)=0.
\]
No scalar-preserving source-gauge identity, momentum regularity, parity, flatness, grading, or bound on vertex depth is needed. The argument applies to the entire operator, not a restricted input field. In particular, it covers all exact-shell vertex modules not treated by the smooth-shell tests or the cubic-jet classification.

## Three curled identities preserving exterior degree on their right

Write \(U_{ab}=p_a\psi_b-p_b\psi_a\) for \(R_\psi\), and use the ordinary double curl
\[
\mathsf R_{ab;cd}=p_a p_c h_{bd}-p_b p_c h_{ad}
                  -p_a p_d h_{bc}+p_b p_d h_{ac}.
\]
The [literal metric response](physical-fk-corrected-line-uncurled-origin-20261119.md#equations-and-scope) is \(B_{\alpha,ab}=M_{a,\alpha}\psi_b+M_{b,\alpha}\psi_a\), with \(M_a=C\Gamma_a\). Its double curl is
\[
\mathsf R(B_\alpha)_{ab;cd}
  =(M_{b,\alpha}p_a-M_{a,\alpha}p_b)U_{cd}
   +(M_{d,\alpha}p_c-M_{c,\alpha}p_d)U_{ab}.
\]
The ordinary curl of the reverse connection \(p_bh_{\mu a}-p_ah_{\mu b}\) is \(-\mathsf R_{ab;cd}\); the reverse flux term gives \(p\wedge\mathcal Q_\alpha(G_4)\). Curling the two actual gauge memberships therefore gives
\[
D_\alpha\mathsf R=\mathcal L_\alpha(p U),\qquad
D_\alpha U=\mathcal J_\alpha(\mathsf R)+p\wedge\mathcal Q_\alpha(G_4).
\]
The fixed nonzero normalizations are incorporated into the constant component maps. The unchanged descendant gives \(D_\alpha G_4=\mathcal W_\alpha(U)\), with constant \(\mathcal W_\alpha\). These equations neither require the gauge complex on \(B\) to be exact nor infer an actual gauge from a zero curl.

Every right-hand side preserves PBW exterior degree. The left-hand derivative has exterior insertion and a PBW contraction carrying one extra momentum. Consequently, **if all three curvatures have zero exterior-degree-32 band, all curvatures vanish**. Otherwise take the highest nonzero exterior band \(d<32\) across the triple. At degree \(d+1\) the three equations force all insertions on that band to vanish. But the common kernel of the insertions is only exterior degree 32, by the wedge-contraction identity.

## Arbitrary base: the first momentum power already kills all curvature

The literal frame caps at exterior degrees 13, 15, and 16 in \(h,A_3,\psi\). Write \(s_d\) for the scale's exterior-degree-\(d\) band with its conformal normalization absorbed. For \(d\ge14\) the pure conformal Einstein tensor is the entire metric equation in that band. Taking its trace and using \(\mathcal E(g s_d)\propto (gq-p\otimes p)s_d\) gives \(\mathfrak m^2 s_d=0\). It follows that:

- \(\mathsf R\) has no exterior degree above 13.
- In exterior degrees at least 17, both matter curls have all coefficients killed by \(\mathfrak m\). The input scale degree is at least 14; every readout term with an extra explicit momentum or a PBW contraction is killed by taking the curl. No frame term reaches that band.
- The top-degree candidates \(U_{32}\) and \((G_4)_{32}\) depend only on the arrays \(p_a s_{29}\) and \(p_a s_{30}\), respectively. The uncontracted scale readouts add three and two PBW labels. In an insertion-plus-contraction route the extra momentum is killed by \(\mathfrak m^2s_d=0\).

Up to this point \(qB=0\) was not used. For **each** momentum \(p_a\), the three curvatures multiplied by \(p_a\) still satisfy the same three curled identities, since the momenta are central. The three products have zero top exterior band. Applying the highest-band argument proves, on every central coefficient module,
\[
\mathfrak m\,(\mathsf R,G_4,R_\psi)=0.
\]
Thus the first momentum power suffices with both uncurled laws, in contrast to the more general [vertex bound without those laws](physical-fk-corrected-77-global-vertex-bound-20261120.md). The unrestricted nonzero cubic example shows this first-power bound cannot simply be replaced by unconditional vanishing.

All contractions on the curvatures now vanish. The curled metric relation gives \(D_\alpha\mathsf R=0\), so \(\mathsf R\) would have to be top exterior, where it has no term. It is zero. The curled reverse law then gives \(D_\alpha U=0\), so \(U\) is entirely top exterior; in particular \(\psi_{30}\) and \(\psi_{31}\) are curl-free. The unchanged descendant leaves possible \(G_4\) only in exterior degrees 31 and 32; its degree-31 band is uniquely determined by \(U_{32}\) because the common kernel of exterior insertions at degree 31 is zero. This restriction also holds before imposing \(qB=0\).

## Use the actual metric gradient and \(q=0\)

Take exterior degree \(d+1\) of the first uncurled law for \(d=29,30\). Write its residual as \(N_{ab}=p_a\xi_b+p_b\xi_a\), with a genuine gauge parameter for each charge and PBW coefficient. For any such gradient,
\[
 g^{bc}(p_bN_{ac}+p_cN_{ab}-p_aN_{bc})=2q\,\xi_a.
\]
In this residual the metric term is \(g_{ab}(D_\alpha\wedge s_d+\text{contraction})\). The extra central momentum in the displayed identity kills the contraction, since it comes from \(s_{d+2}\) and \(\mathfrak m^2s_{d+2}=0\). The corresponding trace of its pure conformal part is \(-9 D_\alpha\wedge(p_a s_d)\). The gravitino term uses \(\psi_{d+1}\). Since it is curl-free, \(p_b\psi_a=p_a\psi_b\); this cancels the terms outside \(2M_{a,\alpha}(p\cdot\psi_{d+1})\) in the trace.

As \(q\xi=0\) on \(B\), put \(f_a=p_a s_d\). We obtain
\[
 D_\alpha\wedge f_a=M_{a,\alpha\beta}v^\beta
\]
for a common \(v\), with its fixed normalization absorbed. This conclusion did not replace \(\psi_{d+1}\) by a gradient and uses no division by momentum.

## Clifford algebra kills the two high symbols

The eleven literal \(M_a=C\Gamma_a\) are invertible and symmetric. Choose the time axis 0 and put \(L_i=M_iM_0^{-1}\) for \(i=1,\ldots,10\). These are conjugates of \(\Gamma_i\Gamma_0^{-1}\). Their Clifford products span the full constant \(32\times32\) matrix algebra; for example the 1,024 subset words are independent by the trace pairing. Hence their joint commutant consists of scalars, also after tensoring with the coefficient vector space.

Exterior duality changes \(D_\alpha\wedge f_a\) into contraction on an alternating tensor \(F_a\) of degree \(32-d=3\) or 2, with a common sign. Eliminating \(v\) against the time equation gives \(F_i=L_iF_0\) on the first index. Fix all spectator indices except the first two, and let \(A\) be the corresponding skew matrix of \(F_0\). Then \(L_iA\) is skew as well, so
\[
 L_i A=A L_i^{\mathsf T}.
\]
But \(L_i M_0=M_i=M_i^{\mathsf T}=M_0L_i^{\mathsf T}\). Thus \(A M_0^{-1}\) commutes with every \(L_i\). It is a scalar matrix; as \(A\) is skew and \(M_0\) symmetric, that scalar is zero. This applies to every spectator choice. Therefore \(f_0=0\), and the displayed wedge equations and common exterior-kernel identity force all \(f_a=0\).

This eliminates \(U_{32}\) and \((G_4)_{32}\), in both parities. With no \(\mathsf R_{32}\), the highest-band argument proves full vanishing. For a general central \(B\) not killed by \(q\), applying the proof on \(B/qB\) forces every surviving curvature coefficient into \(qB\cap\operatorname{Ann}_B(\mathfrak m)\).

The [coefficient replay](../scripts/fk/seal_corrected_77_arbitrary_exact_shell.py) verifies the two curl identities, the actual gradient trace, all eleven symmetric metric Clifford blocks and the full relative-Clifford span. The unrestricted cubic example is not a counterexample: its nonzero four-form lives on a base with \(q\ne0\). This theorem closes the fixed-family physical curvature survival question on every exact-shell coefficient module, but does not lift the independent frozen \(K\) or assert existence of off-shell \(F\).

[Exact Clifford and polynomial receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-arbitrary-exact-shell-20261120/sealed.json).

The [arbitrary-base parity continuation](physical-fk-corrected-77-vertex-parity-20261120.md) eliminates the degree-32 Rarita band without the exact-shell restriction. The literal top scale gravitino is a gamma trace and its curl is killed by ordinary Rarita Euler. The four-form is then top exterior and vanishes under parity, closing the fixed-family physical-curvature test on every central coefficient module.
