# Exact pullback transition near the full common null locus of two spin charts

**Result.** The two previously constructed spin charts admit a regular invertible chain transition on a multidimensional Zariski open containing their entire common null locus. No transverse direction is fixed and no extra square root is adjoined to the base. The transition preserves the actual gauge image on arbitrary fields. This is a two-chart result, not a cocycle for three charts or covariance of the chosen charge lifts.

## Literal spin multiplication and compact factor

Put \(a=s_\alpha,\ b=s_\beta,\ \alpha=a^2,\ \beta=b^2,\ r=ab\), and use the Laurent base
\[
 R_0=\mathbb Q[a^{\pm1},b^{\pm1},v_1,\ldots,v_9],\qquad
 t=r^2+v^2/2=-2\delta,\quad z=t/r^2,\quad \nu=1-z.
\]
The Weyl element is the fixed element of the earlier chart, not the independent two-plane sign control. In the transverse slash basis write \(\Gamma(v)=\operatorname{diag}(V,-V)\), \(\Gamma(v_*)=\operatorname{diag}(A,-A)\), \(A^2=-2I\). Literal Laurent multiplication gives
\[
 U=S_\alpha^{-1}S_\beta=
 \begin{pmatrix}D&-A/r\\-tA/(2r)&D\end{pmatrix},
 \qquad D=-VA/(2r),\qquad \widetilde D=-AV/(2r),\qquad
 D\widetilde D=\nu I .
\]
A tilde on a Clifford element here denotes reversal. The checker verifies the two section inverses, spin form, slash, and dual slash, and verifies that \(D\) preserves the transverse Clifford vector space by conjugation wherever \(\nu\) is invertible. Thus \(D\) is a product of two unit-norm-up-to-scalar transverse vectors in the even Clifford similitude group on that open. The exact ambient pullback \(P_U F=F(U^{-1}\lambda,U^{-1}\theta)\) commutes with the differential and with restriction \(\pi\) over \(R_0\), by the same vector and bivector ideal covariance as for the separate sections.

In \(R_0/(t^3)\) use the unique square root \(\rho=1-z/2-z^2/8\) of \(\nu\) with \(\rho=1\bmod t\), and its inverse \(u_2=1+z/2+3z^2/8\). The norm-one even element \(C=D/\rho\) is in the complexified compact stabilizer \(\operatorname{Spin}(9)\) over this quotient ring. Define \(Y=AVA/(2r^2)\); the Clifford identity \(AVA=2V+\{A,V\}A\) makes it a transverse vector. Direct multiplication gives \(DY=\nu(-A/r)\), \(Y^2=-2\nu I/r^2\). Consequently
\[
 U=\operatorname{diag}(C,C)(\rho I+X),\qquad
 X=\begin{pmatrix}0&Y/\rho\\tY/(2\rho)&0\end{pmatrix},\qquad X^2=-zI
 \pmod{t^3}.
\]
The finite series through \(X^5\) gives
\[
 \rho I+X=\exp(\phi X)\pmod{t^3},
 \qquad \phi=1+z/6+3z^2/40 .
\]
The two scalar coefficients are \(\rho\) and \(1\), respectively. Changing either single section root changes \(r,D,C,U\) by their central signs; it does not change \(z,Y,X\). The sign of \(C\) is therefore retained even though its vector conjugation is sign-blind.

## Strict compact intertwining and the two exact relative lifts

Let \(\mathcal R\) be the compact representation on the sealed relative presentation \(L\), with its left active factor. The sealed compact reference is strict on the actual equivariant cochains \(f\) in both degrees, with the spectator-to-physical variance tested on all 78 multiplicity slots. The 36 literal compact bivectors span the Lie algebra, as checked in this receipt. The archived compact references carry the common normal factor; one can cancel it in the polynomial cochains before specializing. Over characteristic zero the Lie intertwiner is the intertwiner of the connected algebraic spin group: the entries of \(\mathcal R_B(g)f\mathcal R(g)^{-1}\) have zero derivatives along every invariant vector field, so are constant and equal to \(f\) at the identity. This is a regular-function identity, hence applies to the \(R_0/(t^3)\)-valued point \(C\), not only to field-valued points or to the identity sheet of a compact torus.

The actual left active spin lift is sign-sensitive. In the archived signed Fock basis the first doubled torus weight is \(4-|u|\) on active mask \(u\); the checker verifies it from the left quadratic lift on all 256 masks. Thus the central \(-1\) acts there by \((-1)^{|u|}\). The vector, scalar and antisymmetric 36 multiplicities are center-even, and both spinor 16s are center-odd. This fixes the total central character \((-1)^\epsilon\) on each tensor sector and both degrees. In the cochain convention above, the strict compact identity is \(P_C f=f\mathcal R(C)\) with this sign, not with the vector shadow substituted for \(C\).

**Exact compact lift without a new branch.** Over \(\nu\ne0\), define on the central sector \(\epsilon\in\{0,1\}\)
\[
 K_\epsilon=u_2(z)^\epsilon\, u^\epsilon\,\mathcal R_\epsilon(D/u),
 \qquad u^2=\nu .
\]
Here \(u\) is only a device for giving an explicit descended formula: over the free rank-two étale algebra the product \(u^\epsilon\mathcal R_\epsilon(D/u)\) is invariant under \(u\mapsto-u\), since the representation center is \((-1)^\epsilon\). Each entry therefore lies in the original localized base ring. Equivalently this is the canonical weight-\(\epsilon\) extension from Spin to the even Clifford similitude group, evaluated at \(D\) and multiplied by \(u_2^\epsilon\). No choice of a square root on the open is made. Modulo \(t^3\) one can set \(u=\rho\), giving \(K=\mathcal R(C)\). The same compact lift is used on fields and parameters within each actual relative module, with no mixing of the length-one and length-two blocks, hence it commutes with the exact differential. It is invertible when \(\nu u_2\) is a unit. A single section root flip changes it on sector \(\epsilon\) by \((-1)^\epsilon\).

**Exact shear lift.** Replace \(Y/\rho\) by the regular Clifford vector \(\widehat T=u_2(z)Y\). Its lower block is \(t\widehat T/2\), and the checker binds this choice to the linear span of all nine archived raw stabilizers with their actual left and right signs. Let \(\widehat X\) be this two-block matrix, \(N\) its geometric derivation on the ambient complexes, \(n\) the corresponding relative chain map, and \(B_{\rm raw}\) the same linear combination of the restored homotopies. Then \(N_B f-fn=\partial B_{\rm raw}\) over the exact base. In both relative degrees the nine corrected rotations and the radical factors lower the same null count by one; the left active factor does not change the count. Thus \(n^3=0\bmod t\) uniformly in the transverse vector, hence \(n^9=0\bmod t^3\). Use
\[
 M_{\rm sh}=\sum_{k=0}^8(-\phi)^k n^k/k!,\qquad
 M=K M_{\rm sh}
\]
with **untruncated entries**. This is a chain map exactly. The checker verifies all signed row powers for all nine even and sixteen odd arrays before composition. The null specialization of \(M_{\rm sh}\) is unipotent everywhere, so its determinant is \(1\) on the whole null overlap.

Let \(d_{\rm sh}=\det (M_{\rm sh})_s\) in parameter degree. The field determinant is the same by conjugation with the differential after inverting \(\delta\), then equality over the torsion-free base. Work on
\[
 \mathcal U=\operatorname{Spec}R_0[1/(\nu u_2 d_{\rm sh})] .
\]
All three factors specialize to \(1\) on \(t=0\). No new part of the shared null locus is removed, and \(t\) is not inverted. \(K\) and \(M_{\rm sh}\) are invertible on both degrees there. On \(t=0\), \(K\) is an actual \(\operatorname{Spin}(9)\) representation matrix, so its determinant is \(1\) (the connected semisimple group has no nontrivial determinant character). In particular \(\det M_s=1\bmod t\) throughout the common null locus.

## Whole-cochain division and the inverse on genuine gauge

For the shear, use the finite divided difference from the [curve proof](p05_full32_cartan_algebraic_overlap_curve-20261203.md) with \(N,n,\phi,B_{\rm raw}\) just defined. The ambient bound \(N^{36}=0\bmod t\) holds uniformly since the reduced coordinate matrix is strictly upper block and square-zero. Thus \(N^{108}=0\bmod t^3\) in the needed ghost degrees. The degree-107 divided difference \(B_{\rm sh}\) gives
\[
 \exp(-\phi N_B)f-fM_{\rm sh}=\partial B_{\rm sh}\pmod{t^3}.
\]
The exponent here is used only in the truncated ring. Multiply by the compact action on Cartan cochains. Inverse-coordinate variance gives \(P_U=P_C P_{\rho I+X}\) in the same ring, not the reverse order, and \(P_C f=fK\) there. It follows that \(P_U f-fM=\partial(P_C B_{\rm sh})\bmod t^3\) on all parameter and field sources.

A regular parameter lift \(b\) of the right side's parameter homotopy can be made by choosing polynomial representatives of the Cartan cochains, substituting \(\operatorname{diag}(u_2\widetilde D,u_2\widetilde D)\) in the two spinor coordinates, and reducing back to Cartan. This is the inverse compact substitution modulo \(t^3\); only its congruence is required. Representatives can be chosen by a fixed rational linear section, since the defining ideals do not depend on momentum. For each parameter \(s_{\rm par}\) with \(d_L s_{\rm par}=\delta^m e\) in its signed basis, set \(Z=(P_U f-fM)(s_{\rm par})\), \(Y_e=(P_U f-fM)(e)\). Using the **exact** \(U,M\), the congruence implies
\[
 q=\frac{Z-db}{\delta^m}\ \text{is regular},\qquad
 \delta^m(dq-Y_e)=dZ-\delta^mY_e=0.
\]
The two source lengths are \(m=1,2\); since the Cartan cochains are free by scalar extension and \(\delta\) is a nonzero divisor, \(dq=Y_e\) follows exactly. Thus the parameter and field columns \(b,q\) define a regular homotopy \(B\) satisfying \(P_U f-fM=\partial B\), not just a jet.

Lift \(B\) by the sealed degree-one and degree-two sections of \(\pi\). The transition on the actual marked pullback and its inverse are
\[
 (x,l)\mapsto(P_Ux-\partial\widetilde B\,l,\ Ml),\qquad
 (x',l')\mapsto\bigl(P_U^{-1}(x'+\partial\widetilde B\,M^{-1}l'),\,M^{-1}l'\bigr).
\]
Projection to Cartan and the exact homotopy identity verify the pullback condition in both directions. Both maps commute with the differential, so each preserves the actual gauge image \(dJ^2\) without a field equation. No pinned or curve replay is used in this comparison. Compatibility with a third section, with a simultaneous set of charge lifts, or with a kinetic pairing, remains unproved.

[Exact receipt](p05_full32_cartan_multidimensional_overlap-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_multidimensional_overlap.py).
