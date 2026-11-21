# The retained-S0 physical four-form lifts on the punctured cone

20 November 2026. Releasing \(\mathbb S_1,\mathbb S_3,\mathbb S_4\) and retaining only \(\mathbb S_0\), the normalized selected physical four-form lifts regularly on every nonzero null chart, with no inverse of \(p^2\). A single construction works uniformly on each chart and gives global polynomial lifts after multiplying by the twenty-eighth power of the origin ideal. This promotes the earlier one-line result to a result about the full physical four-form module on the punctured mass shell. It is still a changed relation system, not the frozen coupled off-shell \(F,K\).

## From a normalized witness to a whole reference fibre

Let \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(S=R/(p^2)\), and work with the literal Weyl PBW algebra over these rings. Use \(Q=p_0^2-\sum_{j=1}^{10}p_j^2\) for the transport convention, so \(Q\) differs from \(p^2\) only by a sign. Let \(\mathcal T\) be the verified selected physical shell module and \(M\) its four-form projection in the regular PBW carrier. The projection is injective: over the generic null point \(\mathcal T\) is a simple right module and its four-form projection is nonzero, and globally the kernel would be central torsion in the torsion-free \(\mathcal T\). In particular the full PBW four-form \(M\) has generic rank 256; the 84-dimensional number describes only the ordinary four-form polarization component in an ordinary top-volume readout.

Take \(u=(1,1,0,\ldots)\), \(v=(1,-1,0,\ldots)\), and the line \(u+t v\). The [exact degree-three normal witness](physical-fk-selected-S0-full-normal-20261119.md) gives a potential \(A_*(t)\) with the normalized nonzero selected physical four-form at \(t=0\), with zero \(\mathbb S_0\) derivative projection on the whole line. The active right Clifford algebra is constant on this line. Choose constant active right multipliers \(c_i\) such that \((u\wedge A_*(0))c_i\) are a basis of \(M_u\), which is possible by the [simple active action](physical-fk-selected-null-commutant-20261120.md). Map these basis vectors to \(A_*(t)c_i\). Right multiplication preserves the retained constraint and gives a fixed linear lifting map \(L_*:M_u\to\Lambda^3 V\otimes\mathcal D_{\mathbf Q(i)[t]}\). The constant active block and its anticommutation with the radical block do not increase the normal degree. This construction needs no arbitrary momentum-dependent choices of normalized left columns.

## A regular chart identity

Write \(p=a u+b v+z\), \(a=(p_0+p_1)/2\), \(b=(p_0-p_1)/2\), \(z\) transverse, so \(Q=4ab-|z|^2\). On \(a\ne0\) set \(t=Q/4\). The null rotation \(n(w)\) preserving \(v\) and the boost \(h(a)\) are specified by
\[
n(w)u=u+w+\tfrac14|w|^2 v,\quad
n(w)e=e+\tfrac12(w\cdot e)v,\quad n(w)v=v,\qquad
h(a)(u,e,v)=(a u,e,a^{-1} v).
\]
Then \(g(a,z)=n(z/a)h(a)\) sends \(u+t v\) to \(p\). Its spin lift uses only a square root \(\tau\) with \(\tau^2=a\). Over the chart cover, the corresponding shell point is
\[
\bar p=g(a,z)u=a u+z+\frac{|z|^2}{4a}v .
\]
For a polynomial section \(G\in M\), evaluate \(G(\bar p)\) in the literal coefficient carrier using the ring retraction \(b\mapsto |z|^2/(4a)\). Applying \(g(a,z)^{-1}\) now views it as a coefficient vector in the fixed physical fibre \(M_u\) with Laurent-polynomial chart coefficients. This step holds for sections, not just pointwise values: the physical bundle is transported on the punctured quadric, and its equations on the fixed reference fibre have constant coefficients after transport. Apply \(L_*\) to this vector using \(t=Q/4\), and transport the resulting potential forward by \(g(a,z)\).

The curvature of this potential is \(p\wedge A\), is closed, and has identically zero \(\mathbb S_0\) projection over the off-shell chart. On \(Q=0\) it equals \(G\). These statements use only right-active transport, ordinary Lorentz covariance and the exact normal witness. Average the construction over the two signs of \(\tau\) to descend from the quadratic cover to \(R[a^{-1}]\); both terms have the same curvature restriction and both solve the linear equations. Lorentz transport covers the whole punctured null cone by similar charts. In particular this is not an inference from evaluation at a single smooth null point or from a finite Taylor truncation.

## A uniform polynomial bound

It suffices to bound poles on the 330 homogeneous right-PBW generators of the [selected target presentation](physical-fk-selected-null-right-charge-presentation-20261119.md). Their \(G_4\) output weight is 36, with momentum weight two and PBW weight one, so a PBW degree \(j\) coefficient has momentum degree \((36-j)/2\). Substitution of \(\bar p\) costs at most that many powers of \(a^{-1}\).

The combined transformations have much smaller poles than separately bounding their boost and null rotation. On vectors, the polar part of \(g(a,z)\) has image in the line spanned by \(v\); explicitly \(u\mapsto a u+z+|z|^2v/(4a)\), \(v\mapsto v/a\), \(e\mapsto e+(z\cdot e)v/(2a)\). In the inverse, the polar part acts only on the input \(u\). Thus any exterior vector power costs at most one \(a^{-1}\) in either direction.

On spinors let \(E=c(u)c(v)/4\), \(F=c(v)c(u)/4\) for Clifford vectors with positive temporal square, and \(X(z)=-c(v)c(z)/4\). The literal spin matrices obey \(X=FXE\), \(X^2=0\). The boost is \(\tau E+\tau^{-1}F\), and the rotation is \(1+a^{-1}X(z)\). Combining them gives
\[
g_{\rm spin}=\tau E+\tau^{-1}(F+X(z)),\qquad
g_{\rm spin}^{-1}=\tau F+\tau^{-1}(E-X(z)).
\]
The same simple-\(\tau\)-pole bound holds on the dual. Both determinant factors are one. Exterior duality then bounds the pole of either Weyl PBW degree \(j\) action by \(\tau^{-\min(j,32-j)}\), since Weyl-ordered PBW coordinates transform as exterior powers. There are no extra poles from reordering in these coordinates.

The total incoming pole for each degree \(j\) is at most \(36-j+2+\min(j,32-j)\le38\) powers of \(\tau^{-1}\). The outgoing potential costs at most \(2+16=18\) powers, and the polynomial normal-line solution adds none. Thus \(a^{28}\) clears all poles. Averaging the sign of \(\tau\) after clearing leaves an actual polynomial in the momenta. The resulting lift is of \(a^{28}G\), not of \(G\) at the vertex without dressing.

Every null linear form can play the role of \(a\) after covariance. Pure powers of degree 28 of these forms span shell degree 28 by the [harmonic pairing argument](physical-fk-selected-null-commutant-20261120.md#a-finite-bound-on-both-vertex-defects). Since right multiplication by any shell PBW coefficient can be represented by a polynomial off-shell PBW coefficient, the construction extends from the 330 generators to all of \(\mathfrak m^{28}M\), where \(\mathfrak m=(p)\). Consequently the quotient of \(M\) by the physical four-forms admitting a global polynomial lift with retained \(\mathbb S_0\) is supported at the vertex and annihilated by \(\mathfrak m^{28}\).

The [exact transport receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-selected-S0-punctured-global-20261120/exact.json) authenticates the full-spinor normal witness and checks the boost projectors and every linear and quadratic null rotation matrix coefficient against the literal gamma matrices. The exponent 28 is an upper bound. No undressed lift at the vertex, simultaneous metric-gravitino continuation, or repair of the frozen independent ordinary \(K\) follows from this result.
