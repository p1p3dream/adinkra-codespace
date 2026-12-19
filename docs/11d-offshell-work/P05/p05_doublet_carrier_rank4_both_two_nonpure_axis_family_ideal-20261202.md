# Neither-pure (2,2): the localized incidence equals the axis family

Scope: the distinct-response, active-side rank-two and partner rank-three amplitude axes, with good response and joined-graph pivots. This is a scheme-level statement on the four-minor opens of the [cofactor saturation certificate](p05_doublet_carrier_rank4_both_two_nonpure_axis_saturation-20261202.md). It does not classify degenerate minors or extension-field pivots outside these opens.

## The axis ideal in the localized chart

Use a=1 with the three-column cofactor solve for b,c,d, and set u=hat c, v=hat d, f=hat b−uv. The right amplitude chart uses the exchanged definitions. Work over the regular normal ring with all those pivots inverted, either over Q(i) or over the split integral base. The active projected side-profile rank-two ideal is generated on this chart by the two entries of lambda, the opposite graph-offset coefficient of the active amplitude.

Indeed, change coordinates on the four projected rows by the invertible joined graph. The two graph columns on the active side become [I₂;0]. In the two lower rows the middle columns are, up to the side sign convention, lambda z, where z is the normalized middle deviation direction. This follows by applying the middle normal and the normalization k with z k=1. Three-minors of the side table are in the lambda ideal; the ones using both graph columns give all entries of lambda z, whose contraction with k recovers lambda. Thus the equality holds for ideals, not just for geometric rank sets.

Consequently

    J = (lambda_0, lambda_1, u, v, f)

is the axis family ideal in the cofactor chart. On a chart where b=uv has already been substituted the f generator is absent.

## Two ideal containments, before reduction

Let I be the full consistency ideal after retaining all H TN equations, all eight pinned normals, reciprocal equality, and every cleared paired-target and TN-kernel quadratic.

**I is contained in J.** In the quotient by J the scale is the pure active amplitude, the opposite offset vanishes, and the active offset is g_L h_L with G_L g_L+a_L=0, by the literal joined-graph solve. Thus the common H target vanishes. Each pinned outer row is q(m)e_L, a multiple of the canonical H row, so all its outer normals vanish. Its active cleared target is q(m)(G_L g_L+a_L)h_L, and the partner target is zero. The physical-middle and deviation baseline terms carry the product uv and vanish. Consequently every paired-target and TN-kernel equation vanishes in the quotient ring by J, even if that ring is nonreduced. This is an identity of the full incidence equations on the axis family, not a pointwise test.

**J is contained in I after inverting the four-minor.** On the rows selected in the cofactor certificate, the exact identity is

    [B | M_c | M_d+u M_b] (lambda_0,lambda_1,u,v)^T
        = r_selected − f M_b,selected.

Since f and all retained rows belong to I, an invertible selected determinant puts all four remaining J generators in I. Thus I=J on the localized opens. In particular the equations generate J modulo the maximal ideal times J at every point of those opens, as in the Nakayama criterion. The explicit row identity proves the equality directly. The saturation by uv is the unit ideal.

## Pivot scope

At an axis point the four-minor reduces to one of [B | M_c | M_d]. Either side can use any unit choice of the three-column scale minor and this four-minor. The prior receipts give these units at all archived distinct-response rational axis points. No census is rerun. The argument works over extension fields with those same units.

The untested part is the locus where joined or response pivots fail, the scale kernel expands, or every such four-minor vanishes. Rank-three on the partner and distinct responses define the scope here; no inference is made about shared-response or simultaneous profile-rank-drop families. Neither the proof nor its checker uses a metric or a reduction-only tangent obstruction.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_axis_family_ideal.py) · [Axis ideal identity receipt](p05_doublet_carrier_rank4_both_two_nonpure_axis_family_ideal-20261202.json).
