# Any surviving corrected-77 curvature is bounded vertex torsion

20 November 2026. For the fixed corrected 77 frame columns, an arbitrary independent scale, and **any central coefficient module** \(B\), the ordinary Euler equations, ordinary scalar-preserving descent and unchanged matter descendant imply
\[
 q\,(\mathsf R,G_4,R_\psi)=0,\qquad
 \mathfrak m^{995}(\mathsf R,G_4,R_\psi)=0,
 \quad q=p^2,\quad\mathfrak m=(p_0,\ldots,p_{10}).
\]
The exponent is a uniform upper bound, not a sharp one. It is not an assertion that all origin-supported solutions vanish. Known nonuniform origin examples have matter curvature after restricting the input to a field solution; those examples do not establish a nonzero operator identity on every input. The bound proves that on any coefficient module without vertex torsion there is no physical curvature survivor, regardless of flatness, normality or whether the base is cut out by powers of \(q\).

## Clear the Einstein scale equation without inverting momentum

Use the constant frame basis in the [exact normal comparison](physical-fk-corrected-77-ordinary-normal-smith-20261119.md): the 72 unit-basis columns, the line \(X\), and the four trace columns \(A_j=qB_j\). Treat the 77 actual frame entries as the 73 ordinary coefficients and the four trace coefficients multiplied by \(q\). Denote the resulting vector by \(c'\). The corresponding polynomial columns have derivative weights 16 and 12 respectively, taking \(D\) of weight one and \(p\) of weight two.

Choose a constant null dual vector \(n\) with \(a=p(n)\ne0\) at the reference null point. Normalize the independent scale coordinate \(s\) so its metric term is \(s\eta\); the pinned proportionality constant is nonzero. The \(nn\) component of the ordinary linearized Einstein equation is
\[
 9a^2 s= -\mathcal E_{nn}(h_{\rm frame}(c')) .
\]
The sign is for the pinned double-curl convention. This is a polynomial equation even on a nonflat module. Form the rescaled frame-scale pair \((a^2H(c'),-\mathcal E_{nn}(h_{\rm frame}(c'))/9)\) without dividing by \(a\). On any solution its ordinary curvatures are exactly \(a^2(\mathsf R,G_4,R_\psi)\).

Apply to this rescaled pair the actual ordinary curvature variation rows on the declared scalar-preserving source gauges, and the literal unchanged matter descendant on the operator itself. In the Weyl PBW basis these are a finite scalar matrix \(M_n(p)\) with 77 columns and polynomial entries. Every solution over \(B\) satisfies \(M_n(p)c'=0\), since the rescaled pair has the same equations multiplied by \(a^2\). This use of Einstein does not impose a gauge-fixed choice of scale on an arbitrary module.

## An exact full-rank minor exists at the reference null point

At the reference point \(a\) is a unit. On a source gauge variation, ordinary metric descent forces the scale variation to be the one read from a transverse metric diagonal. Thus if the gauge rows of this new matrix vanish, the same frame satisfies the gauge test of the independently verified ordinary normal calculation. That test has rank 76 on the deflated columns: the 72 original pivots and the four trace-deflated pivots belong to independent homogeneous characters. Its only kernel is \(X\).

For \(X\) the canonical gradient-metric completion solves the \(nn\) Einstein equation, and is its unique solution on that point. The resulting unchanged descendant is nonzero: the literal null four-form is zero, the Rarita row has coefficient \(2816/3\), and the constant Clifford insertion \(W^2\) on spinor two-forms is injective. Therefore \(M_n(p_*)\) has rank 77. This is a comparison with the exact prior rank and witness, not a new statistical rank estimate or a new numerical reconstruction of the 77-by-77 minor.

Select any nonzero reference minor \(f(p)\), using those fixed row labels. It is polynomial. Its determinant is homogeneous: on each row the output Weyl degree and symbol weight shift are fixed, and the column weights are fixed. Consequently every nonzero term of the determinant has the same total momentum degree. The right source gauge has weight one, and the unchanged descendant adds one to the four-form weight. The largest residual weight is 27 on an original column and 23 on a deflated column. This uses the literal frame curvature increments \(5,5,6\), and the four weights from multiplication by \(a^2\). Thus the matrix entries have momentum degree at most 13 and 11 respectively, and
\[
          d=\deg f\le 73\cdot13+4\cdot11=993.
\]
Cramer's adjugate identity applies over \(B\) without any flatness assumption. It gives \(f\,c'=0\) and hence \(fa^2(\mathsf R,G_4,R_\psi)=0\). The identical construction with the rotated dual vector and rotated rows gives this statement for all Lorentz translates of \(fa^2\). It leaves the source coefficients central and does not rotate a chosen solution.

## Pass from one homogeneous minor to the whole momentum ideal

The [ordinary Euler and Bianchi identities](physical-fk-ordinary-target-base-change-20261120.md#ordinary-euler-survival-still-requires-mass-shell-support) give \(q(\mathsf R,G_4,R_\psi)=0\) over any coefficient module. We may therefore work with the action of \(S/(q)\) on the curvature. The class of \(fa^2\) is nonzero there, since its value at the reference null momentum is nonzero. The homogeneous degree-\((d+2)\) part of \(S/(q)\) is the irreducible traceless symmetric representation. One proof starts from its isotropic highest monomial of weight \((d+2)e_1\); its Weyl dimension equals the difference of symmetric-power dimensions after removing \(q S_d\), so it exhausts that homogeneous part. Thus the linear span of the Lorentz orbit of \(fa^2\) is the entire degree-\((d+2)\) part. Extending to the algebraic closure to use this orbit, then descending the linear identities, does not affect the coefficient-module claim.

This proves \(\mathfrak m^{d+2}(\mathsf R,G_4,R_\psi)=0\) with \(d+2\le995\). The bound includes data on nonnormal momentum bases, unlike the sharper exact classification on polynomial \(q^n\)-thickenings. It is a bound on the ordinary curvature image, not a determination of the full coefficient kernel at the vertex. In particular it does not turn a curvature-flat potential into an actual gauge on a low-depth base.

The [replay](../scripts/fk/seal_corrected_77_global_vertex_bound.py) checks the source weights, both primary ranks, the conformal Einstein coefficient, the protected literal Rarita row and the harmonic dimension identities. [Receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-global-vertex-bound-20261120/sealed.json). This restricts remaining nonuniform origin cases of the fixed physical operator test; it does not lift the independent ordinary matter gauges to the frozen source or certify irreducibility.

The [square-zero origin replay](physical-fk-frozen-pure-scale-origin-operator-20261120.md) exhibits a genuine pure-scale curvature operator in the unrestricted both-parity comparison on a nonuniform origin quotient. It satisfies ordinary curvature Euler, unchanged descendant and the scalar-preserving source gauge identity. It uses an odd scalar multiplier, so it is not a parity-preserving extension; the independent frozen gauge arrow remains absent.

With the additional assumption of both actual uncurled gravity laws, the [exact-shell continuation](physical-fk-corrected-77-arbitrary-exact-shell-20261120.md) improves the vertex bound to the first momentum power, excludes every exact-shell module, and confines any arbitrary-base curvature to the intersection of the momentum socle with the image of multiplication by the quadric. The older exponent 995 applies without those extra uncurled conditions.
