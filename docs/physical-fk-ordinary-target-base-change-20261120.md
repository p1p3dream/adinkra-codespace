# Exact base-change limits of the ordinary physical target

20 November 2026. The independent ordinary target is now controlled over arbitrary finite central coefficient modules. Its curvature quotient and gauge tower are exact whenever the momentum depth is at least **four**. It reaches every algebraically and differentially Bianchi-closed curvature at depth at least **five**. Both thresholds are sharp. In particular the complete target presentation persists over every homogeneous momentum complete intersection of codimension at most six, including every \(p^2\)-power thickening. This is a statement about the ordinary target, not a lift to the frozen geometric source.

## What exactness means

Work over \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), with origin ideal \(\mathfrak m=(p)\), and let \(B\) be a finite coefficient module over \(S\). It need not be an algebra or be flat over \(S\). Curvature and gauge modules are formed with coefficients in \(B\), using the [literal independent target](physical-fk-ordinary-component-curvature-quotient-20261119.md). Momentum depth here is \(\operatorname{depth}_{\mathfrak m}B\), with no obstruction when the support misses the origin.

| Sector | Actual gauge image equals curvature kernel | Curvature image equals Bianchi kernel |
|---|---:|---:|
| Metric | depth \(\ge 2\) | depth \(\ge 3\) |
| Three-form | depth \(\ge 4\) | depth \(\ge 5\) |
| Spinor one-form | depth \(\ge 2\) | depth \(\ge 3\) |

The exterior gauge-for-gauge tower is already exact at its two parameter slots when the depth is at least three. Including the injectivity of the scalar stage does not change this bound. The spinor factor and any free PBW coefficient factor just replicate the identities.

For a homogeneous regular sequence of length \(c\) in \(\mathfrak m\), the complete intersection quotient has depth \(11-c\). Thus the tower and potential quotient persist for \(c\le7\); Bianchi surjectivity in all three sectors persists for \(c\le6\). In particular no extra curvature-flat, nongauge ordinary potential appears on a single hypersurface or its powers by this mechanism. This does not assert that the kernel of a separate **source** map commutes with the same base change.

## Exterior defects are exact Tor groups

The spinor one-form and the three-form use the cochain momentum Koszul complex with differential \(p\wedge\). Up to its determinant line and standard grading shifts,
\[
H^j(p\wedge;B)\simeq \operatorname{Tor}_{11-j}^{S}(S/\mathfrak m,B).
\]
This gives explicit obstruction modules, not just vanishing tests:

| Defect | Tor index |
|---|---:|
| Curvature-flat three-form potentials modulo actual gauge | 8 |
| Bianchi-closed four-forms modulo actual curls | 7 |
| Curvature-flat spinor one-forms modulo actual gauge | 10 |
| Bianchi-closed spinor two-forms modulo actual curls | 9 |

For the spinor slots tensor the listed group with the 32-dimensional spinor factor. The vanishing thresholds follow from depth, equivalently from vanishing of low cochain Koszul cohomology. Sharpness follows already on coordinate sections with exactly \(d\) surviving momenta. There the complex splits into the regular Koszul complex of the \(d\) live momenta and the zero-differential exterior complex of the \(11-d\) killed axes. The first nonzero cochain cohomology occurs in degree \(d\). Thus depth four can fail four-form Bianchi surjectivity, and depth three can have a flat nongauge three-form, even though the exterior parameter tower remains exact.

## Metric defects: the double curl is different

On the punctured spectrum \(U\), contraction with a vector \(n\) such that \(p(n)=1\) gives the split metric potential and gauge identities. These hold with coefficients in any \(B\), because the chart identities are linear. If depth is at least two, sections of the coefficient sheaf on \(U\) agree with \(B\). For a flat polynomial metric its vector gauge parameter is unique on \(U\), hence glues and extends. For a closed curvature, the local potentials differ by unique vector gauge parameters. Its obstruction to gluing lies in \(H^1(U,\widetilde B\otimes V^*)=H^2_{\mathfrak m}(B)\otimes V^*\), which vanishes at depth three.

There is also an exact description in terms of two fixed metric cokernels over \(S\). Let \(C_F=\operatorname{coker}\mathsf R\) in the free algebraic Riemann slot, and \(C_{\mathcal B}=\operatorname{coker}\mathcal B\) of the first differential Bianchi operator on that slot. The polynomial sequence over \(S\) is exact at the metric and curvature positions. The short exact sequences for the two images, with free intermediate terms, give
\[
\ker\mathsf R_B/\operatorname{im}K_B=\operatorname{Tor}_1^S(C_F,B),\qquad
\ker\mathcal B_B/\operatorname{im}\mathsf R_B=\operatorname{Tor}_1^S(C_{\mathcal B},B).
\]
In the first formula \(K_B\) is the independent ordinary metric gradient on coefficients in \(B\), not an asserted frozen source arrow.

The metric thresholds are sharp. On an axis with \(p=(x,0,\ldots,0)\), the flat metric components \(h_{00},h_{0i}\) modulo gradient give eleven independent constant classes. The closed curvature has just the components \(R_{0i,0j}\), with image \(x^2 R_{0i,0j}\). Its Bianchi defect therefore has dimensions \(55,55\) in degrees zero and one and zero thereafter.

On a coordinate two-plane \(p=(x,y,0,\ldots,0)\), curvature-flat metrics are actual gradients. For Bianchi-closed curvature, any slot with a wholly transverse exterior pair is zero. The remaining closed rows have the following exact forms:

- \(R_{01,01}=b\) is any polynomial. Metric curls supply precisely \(b\in(x,y)^2\).
- \(R_{01,0i}=x b_i,\ R_{01,1i}=y b_i\) for each of the nine transverse indices \(i\). Metric curls supply precisely \(b_i\in(x,y)\).
- \(R_{ai,bj}=p_a p_b h_{ij}\) for active \(a,b\) and transverse \(i,j\), with \(h_{ij}=h_{ji}\). All of these are literal double curls.

Indeed the differential Bianchi rows impose the live two-variable Koszul condition in each pair; \(x,y\) are coprime. The algebraic Bianchi condition and pair symmetry give the indicated symmetric transverse matrix. The three output sectors use disjoint metric inputs. The defect is consequently **one constant and eleven linear classes**, with nothing higher. The [coefficient replay](../scripts/fk/verify_ordinary_target_base_change.py) checks both coordinate cases in degrees zero through three against all 1,210 algebraic curvature basis slots and the literal gauge and curl maps. Modular rank lower bounds pair with integral independent closed columns to give exact characteristic-zero ranks. [Receipt](../results/fk_eq40_20261031/physical-fk-ordinary-target-base-change-20261120/sealed.json).

## Ordinary Euler survival still requires mass-shell support

On any of these bases, and in fact on any central coefficient module, a Bianchi-closed curvature satisfying its ordinary Euler row is annihilated by \(q=p^2\), without localizing. For a four-form this is the identity \(p\wedge\iota_{p^\sharp}+\iota_{p^\sharp}p\wedge=q\). For a spinor two-form, its Euler row is \(WTX-2X\), with \(X=TR_\psi\); tracing gives \(9TX=0\), so \(X=0\). Closure gives \(\slashed p R_\psi=p\wedge X=0\). For Riemann curvature the Einstein row kills Ricci. Contracting the differential Bianchi identity in the other pair gives \(\iota_{p^\sharp}^{(1)}\mathsf R=0\), and the same wedge/contraction identity in the first pair gives \(q\mathsf R=0\).

Thus if \(q\) acts injectively on \(B\), the ordinary Euler test has zero curvature image. If the depth is at least four, the potential classes satisfying the Euler equations in that case are all ordinary gauge. Nonflat origin examples with \(q\)-annihilated curvature do not contradict this result. This target construction supplies no independent ordinary matter gauge arrows on the unchanged frozen source.
