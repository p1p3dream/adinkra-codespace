# The arbitrary-scale normal joint kernel is now classified

20 November 2026. For the corrected 77-column family with ordinary scalar-preserving descent and the unchanged matter descendant, the remaining independent scale on a smooth mass-shell normal line is exactly a **top-radical scalar multiplier annihilated by \(q=p^2\)**, composed with the split scalar source map. It has zero matter curvature. The independent Einstein row kills this last conformal scale as well. This calculation places no extra condition on the scale before solving the stated equations.

## The pure-scale kernel on the reduced shell

Use \(O=k[[q]]\) at a nonzero null momentum, with the literal active and radical charge blocks preserved by transverse Spin(9) on the normal family. Let \(J\) be the exterior radical ideal of the reduced charge algebra. Analyse a minimal **right** active column by factoring out the simple right module of the constant active matrix algebra. This is an exact operation commuting with the transverse action and base change. The internal left active factor is the 256-state Fock module with character \(44\oplus84\oplus128\). It is important to remove the right active factor: its dual carries a separate transverse action and is not an additional left physical polarization.

On \(q=0\), the unchanged matter descendant with closed ordinary curls has a single normalized solution line per minimal active column. The exact prolongations force the curvature into the radical socle, and the [reduced minimal-module solve](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md#exact-full-reduced-solution-at-the-reference-null-momentum) gives the line there. It is a transverse singlet, because Spin(9) preserves the one-dimensional solution and has no nontrivial one-dimensional character.

A pure scale satisfying that descendant must be in radical degrees 15 and 16. This is the [84-row and rank-144 Hessian consequence](physical-fk-no-scalar-completion-20261119.md): the four-form must be in the radical socle, so its transverse rows vanish on each separate scale grade through 14. In the minimal active column, the domains of the two remaining grades are
\[
(\Lambda^{15}R_{16})\otimes(44\oplus84\oplus128),\qquad
(\Lambda^{16}R_{16})\otimes(44\oplus84\oplus128).
\]
The two exterior factors are the transverse spinor \(16\) and the trivial representation, respectively. Neither domain contains a singlet. The scale maps and the descendant are equivariant, so their restricted matter curvature image in the solution line is zero. By the [exact joint scale two-curl kernel](physical-fk-no-scalar-completion-20261119.md#exact-scale-only-matter-kernel-on-the-same-fibre), the remaining scale domain is precisely radical degree 16, including all active columns. Conversely all such columns already give zero matter curls and hence satisfy the descendant.

## No nonzero scale residue lifts modulo \(q^2\)

Suppose a pure scale \(s\) satisfies the unchanged descendant modulo \(q^2\) and has nonzero reduction \(s_0\). By the reduced result, \(s_0\) is in the top radical degree and, after removing the right active factor, has no transverse singlet. Project the lift to its nontrivial transverse isotypic components in that factor. The projection preserves both the descendant and \(s_0\): the full normal family is Spin(9)-equivariant and the representation category over \(k\) on this finite thickening is semisimple.

The [exact smooth-cone mass-support identity](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md#the-mass-shell-support-has-no-higher-thickness-near-the-nonzero-cone) says \(qG_4=qR_\psi=0\) for this lift. Its curvatures thus lie in the \(q\)-multiple of the ambient free coefficient module and satisfy the reduced descendant there. This permitted matter target again consists of singlets after removing the right active factor. The projected lift has no such components. Its two curls are therefore zero modulo \(q^2\).

The [strict two-curl normal theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) then says the literal scale three-form potential reduces to zero modulo \(q\). But the scale-to-three-form readout is injective on the reduced shell, including its top degree. The independent rank-256 readout on that top sector checks the only case not killed by the two curls. This contradicts \(s_0\ne0\).

Consequently the scale descendant map has only simple positive normal factors and no identically zero columns over the normal ring. In full regular PBW coefficients, counting both parities, its exact factors are **4,294,901,760 units and 65,536 copies of \(q\)**. Per minimal right active column they are 16,776,960 units and 256 copies of \(q\). For any central normal coefficient module \(B\), the kernel is the reduced top-radical scale sector with coefficients in \(\operatorname{Ann}_B(q)\). Its matter curvatures are identically zero.

## The complete fixed-family joint operator kernel

The [arbitrary-scale frame exclusion](physical-fk-corrected-77-arbitrary-scale-normal-20261120.md) forces the frame operator to be zero. Its only possible nonzero coefficient entries are the four deflated trace directions in \(\operatorname{Ann}_B(q)\); they multiply columns with actual factor \(q\) and hence give no frame operator.

With no frame, the scale must vanish on the scalar-preserving source gauge image. Its conformal metric response has a nonzero transverse diagonal unless the scale variation is zero; a genuine metric gradient has zero diagonal there. On the normal line the scalar source map \(L(\Phi)=\sum_a D_a\Phi_a\) has a regular right section: choose a charge combination with unit square. The [exact scalar source gauge resolution](physical-fk-scalar-source-origin-20261119.md) identifies its kernel with the declared source gauge image here. Thus the scale row is exactly \(T L\) for a map \(T\) on the scalar image. The section makes the descendant equation for \(T L\) equivalent to the equation for \(T\). Conversely every such scale row from the pure-scale kernel satisfies both descent and the descendant.

In the linear operator test allowing all 32 PBW entries of the independent scale row and the 77 frame coefficients, both parities counted, these kernel statements give exact joint normal factors:
\[
137{,}438{,}888{,}009\text{ units},\qquad
65{,}540\text{ simple copies of }q,\qquad
\text{no higher or zero factors}.
\]
The four extra simple factors are the zero trace operators. These are ranks of the operator presentation, not counts of physical field states. Appending Einstein eliminates every scale operator: in a null-dual direction \(n\) with \(p(n)=1\), the conformal Einstein coefficient is a nonzero unit. No joint physical operator survives. The four trace input classes still represent the zero operator.

The [integer replay](../scripts/fk/seal_frozen_pure_scale_descendant_normal.py) authenticates the two-curl and scale-potential ranks, the unique normalized matter line and the arbitrary-scale frame exclusion. It checks the absence of transverse singlets in both scale grades using the signed Weyl denominator, not the zero-weight count. [Receipt](../results/fk_eq40_20261031/physical-fk-frozen-pure-scale-descendant-normal-20261120/sealed.json).

This classifies the fixed normal operator comparison. It supplies neither an independent off-shell \(K\) on the frozen source nor a verdict on nonuniform origin jets, and it is separate from the canonical GPU cubic diagnostic.

The [global scale multiplier theorem](physical-fk-frozen-global-pure-scale-kernel-20261120.md) extends the full fixed-family joint kernel from normal lines to the polynomial ring modulo every \(q^n\), including the vertex. The remaining scale has the exact 32-wedge-test radical-annihilator presentation; it starts in momentum degree eight at PBW degree 16. Einstein removes every remaining scale operator.
