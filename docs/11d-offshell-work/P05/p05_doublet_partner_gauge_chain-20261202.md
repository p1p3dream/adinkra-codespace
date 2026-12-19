# Direct local gauge maps for the two gravitino partner planes

2 December 2026. The [four-partner extraction and locality test](p05_doublet_four_partner_locality-20261202.md) already includes the second Cartan quartet and rules out the three-vector/one-tensor readout. This note isolates what **does** map locally: retain both old two-form potentials and all four old one-form potentials as independent coordinates. The map is a split injection of gauge complexes with constant coefficients. It is not an action or an implementation of the duality equations.

## Untilted maps on potentials, parameters and reducibility

Put \(u_+=z_1,\ u_-=\bar z_3\) and \(w_+=\bar z_2\wedge\bar z_3,\ w_-=z_1\wedge z_2\), with \(z_2=e_7+i e_8\). Both Cartan copies are in signed stabilizer weight \(+1\). For independent external one-forms \(H_\pm,A_\pm\) and two-forms \(B_\pm\), the direct potential map is
\[
 h=\sum_s H_s\odot u_s,\qquad
 C=\sum_s \big(A_s\wedge w_s+B_s\wedge u_s\big),\qquad s=\pm .
\]
The gauge parameter and first reducibility maps are
\[
 \xi=\sum_s\alpha_s u_s,\qquad
 \Lambda=\sum_s(\beta_s w_s+\lambda_s\wedge u_s),\qquad
 \rho=\sum_s\sigma_s u_s .
\]
Here \(\alpha_s,\beta_s,\sigma_s\) are scalar parameters and \(\lambda_s\) is a one-form parameter. At \(p_7=0\), the actual metric and form gauges give \(\delta H_s=p\alpha_s,\ \delta A_s=p\beta_s,\ \delta B_s=p\wedge\lambda_s\), with \(\lambda_s\mapsto\lambda_s+p\sigma_s\). There is no further reducibility in this signed piece. The same constant slot maps give each external Rarita potential and its spinor parameter using the two four-dimensional Cartan spinor spaces. Their gauge is exactly \(\delta\psi_\mu=p_\mu\epsilon\), without a gamma shift.

For every coefficient of \(p_0,\ldots,p_4\), the checker verifies both the injection and the retraction identities, on fields, parameters and reducibility. In particular the retraction sends the **ambient** actual gauge map to the smaller one, not only the image of a chosen parameter column. Retraction composed with inclusion is identity at every stage. The bosonic chain dimensions (fields, parameters, reducibilities) are \((40,14,2)\); for any nonzero momentum on the plane the two differential ranks are 12 and 2. The external Rarita chain has field and gauge dimensions \((40,8)\) and gauge rank 8; this count does not include the matter spinors or auxiliary fields.

Using these six independent potentials does not itself give the observed four vector wave families. It leaves room for the separate dynamical relations \(G_T^+=-i*F_H^+\) and \(G_T^-=i*F_H^-\); these are not imposed or rechecked here. Reducing this map to three one-forms and one two-form still has the previously certified rank-three versus rank-six obstruction. A duality relation on waves is not an extra gauge map.

## Exact gauge-only boundary on adding \(p_7\)

Apply the actual \(p_7\) coefficient to the fixed untilted inclusions. Modulo their original images the ranks are **14 new bosonic field directions, two new bosonic parameter directions and eight new Rarita field directions**. The untilted potential list therefore cannot simply be regarded as an unchanged constant gauge subcomplex on the six-axis plane.

There is a minimal constant saturation of these fixed images. Write \(M=(0,1,2,3,4,7)\), keep the same \(u_s\), and use the ordinary channels \(h_{M u_s}\), \(C_{MN u_s}\) and \(C_{M\,8\,u_s}\). The doubled Rarita sector now includes \(\psi_7\). In these coordinates the same direct potential, parameter and reducibility formulas apply, using \(w_s=e_8\wedge u_s\) for the one-form channels. The resulting bosonic chain is \((54,16,2)\); the Rarita chain is \((48,8)\). The constant inclusions and retractions pass again on all six independent momentum coefficients, and the exterior gauge ranks at any nonzero six-axis momentum are 14 and 2. The script verifies that these larger spaces are exactly the sums of the original spaces and the coefficient images already forced by \(p_7\), so no other constant directions are needed for **gauge** saturation. This minimality is relative to retaining the stated constant old images; it does not constrain a momentum-dependent re-embedding or a different gauge complex.

Nothing here claims closure under the supercharges, dynamical equivalence of the two potential lists, or an off-shell completion. No finite-tilt charge orbit, two-Maxwell comparison or first-order curvature equation was replayed.

[Receipt](p05_doublet_partner_gauge_chain-20261202.json): a579933d5a646ae6f1db83fec88c2d1cb09253304ee33e246bd583a99c737e95. Two runs matched byte-for-byte.

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_partner_gauge_chain.py
