# The full uncurled equations on the polynomial null cone

20 November 2026. The [global frozen selected-curvature lift](physical-fk-frozen-global-selected-null-surjectivity-20261119.md) already satisfies **both ordinary uncurled gravity laws modulo actual polynomial target gradients** on \(R=k[p]/(p^2)\). Appending the reverse law does not shrink its exact-shell curvature image. The result uses the old typed extraction, not a replacement for either independent matter gauge arrow.

There is a sharp distinction between the new [degree-seven reference-line solution](physical-fk-polynomial-null-line-20261120.md) and this global family. The reference-line curvature begins with a nonzero top Rarita coefficient of degree **one** in \(t\). The global exact-shell Rarita module has no polynomial coefficient of degree **one or two**. The undressed line curvature cannot restrict from a global solution. Multiplying it by **\(t^2\)** does give the restriction of a global polynomial lift, and two is the least possible exponent.

## 1. Identify the actual uncurled defects

Write \(\Delta_h\) for the symmetric metric law and \(\Delta_v\) for the spinor-vector reverse law, using the calibrated \(D_{\rm raw}=\sqrt{i}\,d\), \(\psi_{\rm raw}=-2\sqrt{i}\,v\) convention. The old curvature metric selector is precisely the double curl of \(\Delta_h\). The new exact chart replay assembles the full defects, including time and longitudinal components, for each of the 256 normalized Clifford states and both Gaussian parts. It resolves **2,816 nonzero forward defect cells** and **8,704 reverse defect cells** as actual gradients at \(p=e^0+e^1\), with zero projected residual.

The same replay tests the metric and two-form parameters on the reverse defect and the spinor parameters on the forward defect. In the connection term, a gauge variation \(h_{\mu j}=p_\mu\xi_j+p_j\xi_\mu\) yields
\[
 \Gamma^{aj}p_a h_{\mu j}
   =p_\mu\Gamma^{aj}p_a\xi_j ,
\]
since \(\Gamma^{aj}p_ap_j=0\). The polarized coefficient check does not assume \(p^2=0\). A form gauge gives zero four-form flux, and a spinor gauge changes the symmetric bilinear by a symmetric gradient. The charge action commutes with the central factor \(p\). The projections of both defects therefore depend only on ordinary curvature classes on every chart where at least one momentum coordinate is a unit.

At nonzero null momentum the [exact top-volume calculation](physical-fk-frozen-null-top-volume-readout-20261119.md) identifies the *whole* selected curvature fibre with the 256-dimensional ordinary target. The independently verified reduced module used in the replay has that same dimension and realizes it, not a subspace chosen by fixing one polarization. The reverse residual therefore has zero curl on the entire selected null fibre. Lorentz covariance transports this identity over the punctured cone. Since the polynomial shell ring is a domain, the coefficients of the reverse curl vanish also at the vertex as polynomial identities.

## 2. Upgrade from zero curl to an actual polynomial gradient

For \(\Delta_v\), the polynomial identity \(p\wedge\Delta_v=0\) implies a polynomial spinor gradient. The wedge Koszul complex on the eleven momenta has no cohomology in exterior degree one after reduction by \(p^2\): use the short exact sequence of the polynomial-ring complexes defined by multiplication by \(p^2\). The same argument applies in degree three to the potential form of the unchanged matter descendant if it is imposed modulo the actual exterior gauge image.

For \(\Delta_h\), use the chart \(p_j\ne0\). The double curl is zero if and only if the field is the symmetric gradient of
\[
 \xi_j=\frac{(\Delta_h)_{jj}}{2p_j},\qquad
 \xi_i=\frac{(\Delta_h)_{ij}-p_i\xi_j}{p_j}.
\]
This parameter is unique on each chart and hence agrees on overlaps. Its coefficients extend across the vertex by normality and depth of the quadric. The displayed divisions are only used to prove gluing; the resulting gradient parameters are polynomial elements of \(R\). Both arguments apply coefficientwise in the free PBW basis.

Thus the global selected curvature image and the image satisfying both full uncurled laws are equal, including at the vertex of the polynomial shell. This is equality of modules, not a claim that base change to a nonflat numerical special fibre commutes with the equation kernels.

## 3. Sharp globalization of the reference-line curvature

The independent [ordinary generator theorem](physical-fk-frozen-null-ordinary-generators-20261119.md) starts the Rarita sector in momentum degree three:
\[
 R_\psi(p;C)=
 (p\wedge)\slashed p\,(2-WT)^{-1}\iota_{p^\sharp} C ,
\]
where \(C\) can be restricted to the constant 1,408-dimensional gamma-traceless spinor two-form. The generator admits an explicit constant choice for **every** desired reference-polarization value. For a transverse gamma-traceless \(\psi\) with \(\slashed n\psi=0\), choose \(\bar n\cdot n=1\), \(B=\tfrac12\slashed{\bar n}\psi\), and \(C=2\bar n\wedge B\). Then at \(p=n\), \(TB=0\), \(I C=2B\), \((2-WT)^{-1}I C=B\), and \(\slashed n B=\psi\). Any Clifford-insertion component of \(C\) is killed by the polynomial generator on the shell. The replay verifies this formula and the gamma-traceless projection on all 128 actual independent Euler polarizations and on the specific two-entry reference-line spinor. For the latter the constant gamma-traceless seed is
\[
\tfrac12(e^0-e^1)\wedge(e^2 u_{15}-e^3 u_{14}),
\]
where \(u_j\) is the pinned Clifford spinor of index \(j\).

The generator is cubic, so its restriction to \(p=t n\) has top Rarita coefficient \(t^3 n\wedge\psi\), with the other two top sectors zero. It has a global frozen-source lift by the already verified global source-image theorem and the uncurled equivalence just proved. By injectivity of the top readout at every \(t\ne0\), its complete PBW curvature along the line is exactly \(t^2\) times the newer degree-one line curvature, not just a match of one component at \(t=1\). Polynomial equality then includes \(t=0\). Degrees one and two are absent in the global Rarita module, so no smaller dressing is possible. This is globalization of the **curvature class**, not equality of frame representatives.

## 4. What this settles for the normal deformation

The earlier selected-equation result on \(S/(q^r)\), \(q=p^2\), places every solution in the last normal layer \(q^{r-1}\mathcal T_1\). Both full uncurled laws admit every such curvature: multiply a polynomial representative of an exact-shell lift by \(q^{r-1}\). The equations and gauge maps are central-linear. The gauge-invariance argument and polynomial curvature kernels remain valid at \(q^r=0\): the punctured denominators are units on charts, and the hypersurface ring \(S/(q^r)\) has the same depth at the vertex. Its wedge Koszul complexes in the used degrees follow by reduction of the free complexes by \(q^r\). Thus this is also the full curvature solution under the uncurled laws, and **no nonzero shell curvature deforms normally to \(q^2=0\)**. This statement does not cover arbitrary vertex-supported coefficient rings.

These conclusions leave the frozen off-shell issue intact. No independent regular spinor or two-form \(K\) is supplied, and the existing nonsplitting of ordinary null potentials under little translations forbids interpreting the curvature lift as a covariant choice of ordinary potential representatives. They also do not change the actual 77-column kernel.

[Exact full-defect and globalization receipt](../results/fk_eq40_20261031/physical-fk-frame28-literal-first-lift-20261120/global-uncurled-shell/global-uncurled-shell-sealed.json).
