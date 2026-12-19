# Independent mixed three-form curl coefficient in the \(G_2\) seven

2 December 2026. The bounded benchmark in the [coefficient gate](lambda-threeform-coefficient-gate.md) passes. In the gravitino definitions of the [pinned four-charge formulation](https://arxiv.org/abs/2101.11671v3), the coefficient of the auxiliary in the mixed three-form variation is \(-1/6\). It was extracted from the prepotential curl, not from either quoted transformation coefficient.

## Source slice and normalization

Take a single raw antisymmetric \(V_{ij}\) prepotential column, set the other prepotentials and all seven internal momenta to zero, and project the \([2,2]\) curvature to its \(G_2\) seven. The projection from two-forms to vectors is \(P_7(\omega)^k=\varphi^{kij}\omega_{ij}/6\), with the full ordered pair sum. The bispinor normalization is Appendix A.1, so the bispinor of \(\epsilon\sigma_a\bar\lambda\) is \(-2\epsilon_\alpha\bar\lambda_{\dot\alpha}\). All contractions use these factors before solving for the coefficient.

On this slice Eq. (2.2c) reduces to \(C_{\alpha\dot\alpha,ij}=[D_\alpha,\bar D_{\dot\alpha}]V_{ij}/2\), and Eq. (C.2c) gives \(W_{\alpha,ij}=-\bar D^2D_\alpha V_{ij}/4\). Its conjugate is \(-D^2\bar D_{\dot\alpha}V_{ij}/4\), using \(D^2=D^\alpha D_\alpha\) and \(\bar D^2=\bar D_{\dot\alpha}\bar D^{\dot\alpha}\). The scalar and vector partial invariants and the Kaluza-Klein strength are zero on the slice. Thus Eq. (C.9d) has \(J^k=-(i/2)\varphi^{kij}W_{ij}\), and Eq. (2.8a) gives \(\lambda^k=\varphi^{kij}W_{ij}\). Here \(\chi_{ij}=W_{ij}\), \(\chi_{ijk}=0\). Substituting these into Eq. (2.6) gives \(\psi_a=0\), \(\psi_i=0\), \(\psi_a{}^j=0\), and \(\psi_i{}^j=-\pi_{14}(W_i{}^j)\). The last is nonzero on the chosen raw columns, but its contribution to the projected mixed variation is zero by Appendix B.4. In particular it was not set to zero before the \(G_2\) projection.

For a chiral parameter, the direct supercharge computation projects \(Q_\beta C\) at \(\theta=0\). The equality there with \(D_\beta C\), together with Appendix A.2, gives, before the \(G_2\) projection,
\[
 \epsilon^\beta D_\beta C_{\alpha\dot\alpha,ij}\big|
  = 2\epsilon_\alpha\bar W_{\dot\alpha,ij}\big|
     + i\,\partial_{\alpha\dot\alpha}
          \big(\epsilon^\beta D_\beta V_{ij}\big)\big|.
\]
The second term is a gradient. With internal momentum zero, the mixed curvature is the external curl of \(C_{aij}\); a compensating three-form gauge shift also drops out of that curl. After projecting, \(\bar\lambda^k=6P_7(\bar W)^k\). The curl coefficient is therefore fixed by the ratio of \(2\epsilon_\alpha P_7(\bar W)^k_{\dot\alpha}\) to \(-12\epsilon_\alpha P_7(\bar W)^k_{\dot\alpha}\). No potential-level Wess-Zumino gauge section is used. The conjugate follows by the real structure of the prepotential and the real recovered coefficient.

## Exact column and holdouts

The code fits the coefficient only from the exact nonzero curl cell of the raw \(V_{01}\) column, odd monomial \(\theta^1\theta^2\bar\theta^{\dot 1}\) times an odd component coefficient, \(\epsilon^1\), and \(p=(1,0,0,0)\). All internal indices in the receipt are zero-based. The projected direct curl cell is \(1/3\); the auxiliary curl cell before applying the coefficient is \(-2\). This yields \(-1/6\). The deliberate \(+1/6\) choice leaves residual \(2/3\) in the same cell.

Three holdouts use different internal pairs, supercharge labels and momenta, including the external null choice \(p=(1,0,0,1)\); all six curl coordinates in each holdout agree exactly at the fitted coefficient and reject the sign mutation. A symbolic check then verifies all 192 spinor/curl/monomial cells with four independent external momentum variables in the projected sector. Thirty of those cells have nonzero auxiliary response. The 27 completed four-charge controls are used by receipt, not rerun.

This certifies the source-normalized coefficient on the external curl in the \(G_2\) seven on the declared \(V_{ij}\) sector. It is not an all-prepotential component reconstruction, a physical matching to the frozen scalar witness, a hidden-charge result, or full-32 closure.

Replay:

    python3 scripts/offshell11/p05_lambda_threeform_curl.py

[Receipt](p05-lambda-threeform-curl-20261202.json) SHA-256: 53bb9befae55af1c116cc4f48608fe3557ea838c8863750f28f22d9966b95357.
