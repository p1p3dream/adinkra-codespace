# Neither-pure (2,2): a cofactor saturation certificate at both amplitude axes

Scope: the regular TN-free neither-pure chart with unit response, middle and joined-graph pivots. This proves a localized unit ideal exactly on the axis charts described below, before taking any residue field. It does not claim all extension-field axes or zero-pivot loci are covered.

## Keep the complete consistency ideal after the cofactor solve

Write the scales as (a,b,c,d)=(s_L,t_L,s_R,t_R), and let M have the four common H TN rows and the eight pinned transverse outer-profile rows. On the left amplitude chart a=1 choose three rows whose minor in columns b,c,d is a unit e. The remaining scale coordinates on the candidate line are the cofactor solution

    (hat b,hat c,hat d)^T = −adj(N) M_a,selected / e.

Every remaining linear row is retained as the vector r=M(1,hat b,hat c,hat d)^T. Retain also the paired-target and TN-kernel quadratics on the two pinned transverse generators, cleared with the common product, and the reciprocal residual f=hat b−hat c hat d. These are all equations on the same scale line. In particular the cofactor step does not assume the linear rank stays three: a rank-four case simply has a nonzero remaining row.

Put u=hat c, v=hat d. Recall the [exact amplitude factorization](p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.md) M_a=B lambda, where the two entries of lambda are the opposite graph-offset coefficient and B has the actual common TN and pinned-normal rows. On any four selected rows let

    E = [B | M_c | M_d + u M_b],        Delta = det E.

The following identity holds before imposing the reciprocal equation:

    E (lambda_0,lambda_1,u,v)^T = r_selected − f M_b,selected.

It is the cofactor-chart version of substituting b=cd, with the reciprocal residual explicitly retained. By the adjugate identity, Delta v is in the ideal of the retained rows and f. Multiplying by u gives Delta uv in that ideal. After inverting the regular H pivots, e, and Delta, the ideal contains uv. Therefore saturating by uv gives 1 exactly. The full ideal with every cleared quadratic is also the unit ideal; no quadratic was dropped to obtain a putative surviving solution.

On c=1 use the analogous three-column minor, solve a,b,d, put u=hat a, v=hat b and f=hat d−uv, and use the left opposite coefficient factorization of M_c. The same identity applies with the two labels exchanged.

## Coverage and denominators

The required units are the projective normal coordinates, response minors and response normalizations, middle-deviation normalization, joined graph pivot, the three-column scale minor e, and the four-row minor Delta. The chosen TN kernel uses a fixed literal rank-six pivot. The result is an identity over the characteristic-zero localization, or over the split integral model localized at the same units before any residue reduction. It is not an empty saturation computed only over F13.

The determinant has the exact form Delta=Delta0+u Delta1. At every one of the 3,176 previously certified rational axis residues the cofactor minor e can be chosen because the scale kernel is precisely the active axis. A Delta0 unit is available by the four-minor certificate; u reduces to zero there. Those residues are covered without imposing that uv, or either departure variable, is a unit before the saturation. The same proof covers any extension-field axis for which these pivots are units. It does not cover axes with no such four-minor, expanded scale kernels, or an unclassified extension-field normal reduction. No new residue census is needed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_axis_saturation.py) · [Cofactor saturation receipt](p05_doublet_carrier_rank4_both_two_nonpure_axis_saturation-20261202.json).
