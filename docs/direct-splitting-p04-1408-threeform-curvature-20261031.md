# A gauge-invariant three-form coupling to the 1408 fermion

For the old covariant three-form potential \(A_3\), define
\(F_4=p_\flat\wedge A_3\). The degree-one map

\[
U_B(A_3,\epsilon)^{ab}
 =P_{1408}\bigl(\Gamma^i\Gamma^j F_{ij}{}^{ab}\epsilon\bigr)
\]

has the correct primal twoform-spinor target and annihilates the old
gauge variation \(\delta A_3=p_\flat\wedge\lambda_2\), because
\(p_\flat\wedge p_\flat=0\). The exact coordinate test covers all
11 basis momenta, 55 twoform gauge parameters, and three spinor controls,
1,815 zero outputs. The raw map passes all 55 Lorentz generators on
three held-out inputs, 165 checks; dropping the metric conversion fails
a boost canary. The projected map is not zero: \(A_{123}=1\) at
\(p=e_0\) produces 55 sparse \(W_{1408}\) terms.

The constant return to the old three-form is the cyclic contraction
\[
Y_B(W,\alpha)_{abc}
 =\sum_{\mathrm{cyc}(a,b,c)}
  (C\Gamma_a)_{\alpha s}\,\eta_b\eta_c W^{bc,s}.
\]
It passes 165 all-generator Lie checks and a missing-metric mutation.
For the same source and charge pair \((\alpha,\beta)=(0,0)\), the
spatial target component is \((Y_BU_BA)_{123}=-7/5\), nonzero modulo
old three-form gauge at \(p=e_0\).

The same curvature map can act on the canonical form165-X0 summand
of the displayed auxiliary module. Its complete joint gauge image has
1,024 generators; 768 have nonzero three-form projection, totaling
4,320 source cells. Each projected gauge form is
\(p_\flat\wedge\Lambda_2\), so the curvature map annihilates all
32 new charges on every generator, 32,768 ordered residuals. This is
an additional **strict source-descent** channel on the selected
auxiliary copy. Independent receipt:
`new_fermion1408_f4_joint_gauge_independent_audit.json`
(SHA-256 `bd4b382a778cff0b8aa96a3912d4fdef7b32dc9d295ce8a318a95feb6a48a6d3`).
Its global polynomial extension follows by the same typed covariance
and open-cone density argument used for the hook429 channel.

This is an exact, nonduplicate *available channel*, not a cancellation
of the old-threeform cross defect. Its normalization, the remaining
old-boson and auxiliary cross blocks, the \(W\) gauge graph, and full
supercharge closure remain open. The producer receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_threeform_curvature.json`
(SHA-256 `9ee99f76eb53809c1f10a2f36615bc5de9990223e7f1d476d655bf5610ed7f44`).
Independent replay: `new_fermion1408_threeform_curvature_independent_audit.json`
(SHA-256 `b76b53addb64273f1c60d974b3bf275714b7124e46bf8f73d4dd4fe8c00789c7`).
