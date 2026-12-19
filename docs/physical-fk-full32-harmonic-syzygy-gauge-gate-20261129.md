# Harmonic syzygy gauges fail the buried physical-line character test

29 November 2026.

The unburied torsion route cannot recover the ordinary old physical fields through a regular gauge-descending projection. A new flat-gauge candidate uses the harmonic syzygies of the massless active simple in a normalized null chart. These gauges use actual polynomial Clifford maps, not a reweighting of whole exterior degrees. The second gauge has reduced null socle/top dimensions \(16/135\) after active matrix extraction, which already rejects it. A compact-character argument rejects every finite untwisted sum of these syzygies and their Ward duals, even when dimensions have been made to match. This is a scoped normal-chart obstruction, not a global off-shell no-go.

## Why the regular old-field readout selects the buried route

Near the generic null divisor the ordinary old gauge quotient \(H_{\rm old}/\operatorname{im} G_{\rm old}\) is torsion free: its ordinary gauge image has constant rank and locally splits. For any regular projection to it that actually descends through the new gauge, \(P:M\to H_{\rm old}/\operatorname{im}G_{\rm old}\), one has \(P(T)=0\) on the torsion of the new quotient. The specialized projection then kills the entire \(T/qT\) image in the null fibre. In the [unburied mechanism](physical-fk-full32-unburied-null-line-torsion-gate-20261129.md), that simple is the **whole** null Euler kernel modulo gauge. Thus no old physical class can be recovered by this projection, even if that kernel happens to have the correct compact types \((44+84)\mid128\). This is specific to a regular gauge-descending old-field readout; it is not an argument against some different identification defined only on solutions. No inverse-\(q\) identification is used.

## A concrete flat polynomial gauge family

Use the verified [normalized harmonic complex](physical-fk-selected-normal-exact-Betti-20261120.md). After the regular normal charge chart and active matrix extraction, the local radical algebra over the central normal ring \(O\) is
\[
 A=O\langle x_1,\ldots,x_{16}\rangle/
 (x_i x_j+x_j x_i\ (i\ne j),\;x_i^2-\pi),
\]
where \(\pi\) is a unit times \(q\). Its augmentation simple \(k\) is killed by all \(x_i\) and \(\pi\). Let \(H_r\) be the homogeneous harmonic polynomials of degree \(r\) on the 16-dimensional radical spin space \(N\), and \(P_r=A\otimes H_r\). In left-module coordinates the readout is
\[
 d_r(a\otimes f)=\sum_i a x_i\otimes\partial_i f .
\]
Since \(d^2=\pi\Delta\), the \(H_r\) restrictions give strict complexes. Use the finite free raw fields \(P_r\), actual gauge generators \(d_{r+1}:P_{r+1}\to P_r\), and the \(d_{r+2}\) and higher harmonic maps for the parameter relations. Left \(A\) action descends and the previous active matrix factor restores all strictly closed charges in this chart. The harmonic resolution is exact, so the actual field quotient is the image
\[
 Z_r=\operatorname{im}d_r\subset P_{r-1}.
\]
This is a concrete, degree-mixing polynomial gauge presentation in its normalized chart. For \(r=2\) the parameters of the readout are the traceless symmetric two-tensors, with coefficient maps given by multiplication by the \(x_i\). The image quotient is free over the central local divisor ring, even though it need not be projective as a Clifford module. Thus the displayed map \(P_r\to Z_r\) remains surjective on specialization and the gauge rank does not jump. For \(r\ge2\), the inclusion \(Z_r\subset P_{r-1}\) also remains injective, since its cokernel \(Z_{r-1}\) is centrally free.

For \(\pi\ne0\), \(Z_1=A\), and \(d_1:A^{16}\to A\) is onto since each \(x_i\) is invertible there. Hence \(Z_2\) has generic central rank \(15\cdot 2^{16}\) in the active multiplicity. The restored per-parity dimension is \(125{,}829{,}120\), an admissible full-32 multiple of 32,768. This is a field-quotient calculation, not an old-action embedding or a Lorentz-polynomial realization at all eleven momenta. The branch fails below before either would be needed.

## Exact reduced socle and top

Let \(J\) be the augmentation ideal of the specialized exterior algebra and write \(\bar Z_r=Z_r/\pi Z_r\). Minimality of the harmonic complex gives
\[
 \operatorname{Top}(\bar Z_r)\simeq H_r.
\]
Indeed the next differential has entries in the \(x_i\), and \(\pi=x_i^2\) already lies in that ideal. For \(r=1\), \(Z_1=(x_1,\ldots,x_{16})\). The two normal socle vectors are the full ordered word \(\omega=x_1\cdots x_{16}\) and the weighted constant \(\pi\cdot 1\) of this lattice; every generator kills both after specialization. The top is the degree-one spin representation \(N\). Thus \(\operatorname{Soc}(\bar Z_1)=2\cdot\mathbf 1\) and \(\operatorname{Top}(\bar Z_1)=N\).

For \(r\ge2\), the socle of \(\bar Z_r\) is inherited by inclusion into \(\bar P_{r-1}\). The socle of that free exterior module is \(\omega\otimes H_{r-1}\). In fact this whole socle lies in \(\bar Z_r\). Multiplying an \(\omega\)-column by any \(x_i\) gives \(\pi\) times a word of degree 15. For \(r=2\) that divided output belongs to \(Z_1\). For \(r\ge3\) it belongs to \(Z_{r-1}\) because \(d_{r-2}d_{r-1}=0\) and division of the common factor \(\pi\) in central free \(P_{r-2}\) cannot change the zero equation. Thus every \(\omega\)-column maps to zero in \(Z_{r-1}/\pi Z_{r-1}\), and there are no other socle vectors. The top volume is trivial under compact \(\operatorname{Spin}(9)\). Hence
\[
 \operatorname{Soc}(\bar Z_r)=H_{r-1},\qquad
 \operatorname{Top}(\bar Z_r)=H_r \qquad(r\ge2)
\]
as compact representations, with gradings suppressed only for this necessary test. In particular the second gauge has socle and top \(16,135\). Its difference is \(-119\), not the required \(1\) or \(-15\) for a buried invariant line. The exact harmonic dimensions give an even larger-magnitude discrepancy at higher degrees.

## Character obstruction even after adjoining Ward duals

Consider a finite direct sum of these \(Z_r\), their Ward duals, and regular free summands, with the same untwisted compact multiplicity labels at both signs. Additional external little-group twists or nonsplit extensions are not included. Free summands contribute equal socle and top. A Ward dual exchanges the two, and the harmonic representations have self-dual compact characters. Thus the original socle-minus-top character has the form
\[
 m_1(2\mathbf1-N)+\sum_{r\ge2}m_r(H_{r-1}-H_r)
\]
for finitely supported **signed** integers \(m_r\). By local freeness all socle lines are buried. The required character for an invariant physical line is \(\mathbf1\) or \(\mathbf1-N\): after quotienting, subtract the physical trivial line and add either zero or its one spinor replacement \(\operatorname{Hom}(N,\ell)\). This uses the proved equivariant replacement test and compares with the dual of the top at opposite momentum.

For each \(r\), \(H_r\) has a unique Cartan highest-height term of weight \(r\omega_4\), where \(\omega_4\) is the spinor highest weight. In \(\operatorname{Sym}^r N\) it is the product of the highest-weight vector \(r\) times, and the trace target \(\operatorname{Sym}^{r-2}N\) cannot contain it. At the largest \(r\ge2\) with \(m_r\ne0\), no lower harmonic degree contributes that weight, and the proposed physical characters have height at most that of \(N\). So \(m_r\) must vanish, and descending induction removes all higher terms. Finally no integer multiple of \(2\mathbf1-N\) equals \(\mathbf1\) or \(\mathbf1-N\). Therefore balancing numerical counts with dual copies cannot repair the required pairing in this family.

This stops the harmonic-syzygy gauge architecture before kinetic fitting. A direct sum involving nontrivial little-group twists, a different linked gauge, or new coupled extensions may have different characters; none is tested here. No independent \(F/K\) result, physical readout on a successful candidate, or irreducibility theorem is claimed.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-harmonic-syzygy-gauge-gate-exact.json) binds the existing normalized harmonic resolution and the physical-line filters, checks the compact highest-height arithmetic, and tests the actual weighted gauge image and socle/top in a four-generator exact control. The 16-generator and all-degree claims use the identities above, not interpolation from the small control.

The [twisted Ward-pairing follow-up](physical-fk-full32-harmonic-twist-quadric-pairing-20261129.md) exhibits an exact character-balance identity with twists, then excludes the actual one-line pairing for the declared equal-multiplicity sums using directional cohomology rather than the old character obstruction.
