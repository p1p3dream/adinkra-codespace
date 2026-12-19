# P04 new-fermion cross-block slice

The displayed ten-copy bosonic auxiliary has two nonzero cross-block defects at
the nonnull momentum (p=e_0). A gamma-traceless vector-spinor (W_{320})
can carry both tested channels. This is a bounded feasibility result, not a
correction to the supersymmetry transformations.

Let (F_{m old}=V\otimes S=32\oplus320), with the metric convention
\(\eta=(-1,+1^{10})\). The exact Lorentz intertwiners are

\[
 t(\psi)=\sum_u\Gamma_u\psi_u,\qquad
 j_u(\epsilon)=\eta_u\Gamma_u\epsilon,\qquad
 P_{320}=1-\frac{jt}{11}.
\]

The receipt verifies (tj=11), all 55 Lie generators on every basis vector
of both maps, and gamma-tracelessness of the two projected witnesses. Omitting
the metric from (j) fails a boost covariance canary.

| Cross-block cell | Full numerator | 32 projection | 320 projection |
|---|---:|---:|---:|
| (X_0\,FB), charge pair (00), old boson index 20, auxiliary transverse vector (e_1) | (-6) | (0) | (-6) |
| (BF\,Y_0), charge pair (00), scalar auxiliary, old boson index 11 | (-4) | (-36/11) | (-8/11) |

The first cell is divided by six in the archived old (FB) law, so its
320 contribution is (-1). The second uses scalar coefficient (-135/22),
giving a 320 contribution (540/121). These two separately typed cross-cell
coefficients are nonzero. They do not imply one simultaneous choice of new
maps solves the complete cross blocks.

The scalar-to-320 degree-one channel is explicit:

\[
 S\longrightarrow W_{320},\qquad
 \epsilon\longmapsto P_{320}(p_u\epsilon).
\]

At (p=e_0), its time component is (10\epsilon/11), hence its rank is 32.
The projected displayed scalar return map satisfies
\(P_{320}Y_{\rm scalar}(e_0)=2P_{320}(e_0\otimes\epsilon)\)
on all 32 spinor columns. Thus the derivative parity and a concrete map,
not only a character multiplicity, support this scalar cross channel.

The proposed same-grade block degrees are
\(B_{\rm old}\to W:1\), \(W\to B_{\rm old}:0\),
\(A\to W:1\), and \(W\to A:0\). The 320 projection of old (FB)
provides a degree-one old-boson-to-(W) test map. The projected scalar
return above provides the degree-one (A\to W) test map. The other two
legs can be restricted from the displayed (BF) and (X), but no full
intertwiner equations or gauge descent for these new legs have been solved.

The candidate (W=320\oplus1408) has dimension 1728, thirteen above the
conditional (A\to A) rank gap 1715. This does not satisfy the separate
total parity gap 1890, nor the generic full-32 Clifford divisibility bound.
The 1408 summand has only a representation-channel inventory, not a tested
operator or rank. The independent B5 inventory receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json`
(SHA-256 `f9a552cab9f18072ea0209c5cc7f7517a752fb1ea240098ab0dc2f301556436a`).

## Natural projected gauge presentation

The four natural projected legs
\(B\to W=aP_{320}FB\), \(W\to A=bX|_W\),
\(A\to W=cP_{320}Y\), \(W\to B=dBF|_W\)
cancel the two cells separately with \((a,b,c,d)=(1,-1,1,-11/2)\).
This does not define a quotient map. Give (W) the projected old-fermion
gauge (K_W=P_{320}K_\psi), and keep the joint auxiliary gauge
\(K_A=\operatorname{span}_{\beta,\epsilon}
X_\beta K_\psi(e_0)\epsilon\), rank 352.
This (W)-gauge direction is not arbitrary for the natural (B\to W)
leg: the old boson gauge vector (h_{01}) has archived
\(6FB_0(h_{01})=3K_\psi(e_0)\epsilon_0\), so its projected image is
\(P_{320}K_\psi(e_0)\epsilon_0/2\).

For gauge spinor \(\epsilon_0\), charge \(\beta=17\), and the first
transverse form11-X0 coordinate, exact evaluation gives
\[
 (X_{17}P_{320}K_\psi(e_0)\epsilon_0)_{e_1}=1/11.
\]
Every vector in the **joint** (K_A) has zero in that coordinate because
the form11-X0 map takes only the source vector slot, and every
\(K_\psi(e_0)\epsilon\) has source slot (e_0). Thus the proposed
\(W\to A\) leg fails descent. The distinction matters: (K_A) is the
span over charges of the gauge images, not (X_\beta(F_{\rm old})) for one
fixed charge. Its rank 352 does not make the transverse coordinate gauge.

Independently, \(BF_0 P_{320}K_\psi(e_0)\epsilon_0\) has old-boson
gauge-quotient coordinate 11 equal to \(-2/11\); multiplying by
\(d=-11/2\) gives (+1). The natural \(W\to B\) leg also fails descent.

For the stipulated (K_W=P_{320}K_\psi) and fixed (K_A), there is a
stronger one-channel obstruction than failure of the displayed ansatz.
The exact B5 inventory gives
\(\dim\operatorname{Hom}_{\mathrm{Spin}(11)}(S\otimes W_{320},V)=1\).
The nonzero restriction of form11-X0 spans it. Therefore every
degree-zero (W\to\)this auxiliary copy is a scalar multiple of that
restriction. The gauge coordinate (1/11) forces its coefficient to zero,
while the old-boson-to-A cross defect in the same nongauge copy is (-1).
No choice of the remaining W320 maps can cancel that defect under this
particular gauge presentation. This does **not** exclude another (W)
gauge graph, a modified auxiliary quotient, or compensator maps.

Reproduce: `python3 scripts/offshell11/p04_new_fermion320_natural_gauge_gate.py`.
Receipt: `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_natural_gauge_gate.json`
(SHA-256 `69f4c8fdc1ddaf7005366fb033a0460b271527a8a5c0a9f98678fb3e79de1fd4`).
The independent gauge-cell audit is
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_gauge_independent_audit.json`
(SHA-256 `47c27e392a8462e3a93cc82a7c9e0a0d3cd99c103ddccb5eabec952e5a769195`).

Reproduce: `python3 scripts/offshell11/p04_new_fermion320_cross_slice.py`.
Receipt: `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_cross_slice.json`
(SHA-256 `26507782e5ca3b0decc769271ffb459e021cefc36bc2b64f1ce1dc7c67c58c11`).
