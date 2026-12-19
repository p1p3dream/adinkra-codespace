# Neither-pure (2,2): a rational transverse test and a component-local obstruction

Scope: the regular TN-free, neither-pure H locus for the fixed c=0 returns at total and visible rank four. This note descends the actual transverse system to a rational normal chart and obtains an open obstruction on the components detected by the [two off-diagonal H witnesses](p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.md). It does not classify all components or assume the residual locus is empty.

## Eliminate the normalization square root

Use a projective scale representative (hat s_L, hat t_L, hat s_R, hat t_R) whose common product p is nonzero. Let hat Gamma_i be the graph-to-outer offsets found from the unnormalized common-shift equations. The normalized equations use alpha with alpha²=1/p and give

    s_i = alpha hat s_i,     t_i = alpha hat t_i,
    Gamma_i = alpha hat Gamma_i.

For a transverse row with specified physical middle coordinate m, write its physical outer component as alpha u. Leave the six common TN shift variables xi and all four literal middle-probe deviation coordinates d_i unscaled. The literal matrices satisfy three exact zeros: the corrected outer baseline vanishes on physical outer coordinates; the middle-to-outer probe vanishes on the middle and TN coordinates; the outer-channel middle probe also vanishes on the middle and TN coordinates. The checker binds all three equalities.

Thus the outer-channel graph and middle coordinates of the row are alpha g(u) and alpha M(u). Its actual outer read is O(m,xi,d_i), independent of u. The normalized outer equation gives the rational equation

    p O(m,xi,d_i) = g(u) hat Gamma_i + hat s_i (M(u) k_i) h_i.

The outer-channel profile normal drops the common alpha. The middle-channel condition is

    B_i(u) = g_mid(m) hat Gamma_i + hat s_i (d_i k_i) h_i,

with the same middle profile normal as before. These equations are equivalent to the full transverse test on this chart: recovering the original outer coordinates requires only multiplying u by either nonzero alpha. In particular both square-root signs have exactly the same consistency test. All 18 unknowns are retained; this is a change of coordinates, not a restriction to pure physical middle or a choice of TN shift.

## An open pre-metric failure at each detected component

The two actual H rows translate any solution of the rational equations (divide their physical outer entries by alpha), so the coefficient matrix has rank at most 16 everywhere on the chart. A nonzero augmented 17-minor is therefore an open obstruction. The sign-free checker evaluates that system at the residue of each certified H witness, using the unnormalized scale and graph offsets. Both transverse generators have augmented unit minors in each case. This does not rerun the Hensel or diagonal calculations.

Each witness is a smooth point of the two-dimensional feasible normal image. The rational rank-three scale chart has only one projective scale line there, so there is no alternative scale or TN lift to test on the same normal chart. Each irreducible feasible normal component containing a witness has a dense open subset that fails the transverse equations. On each such component, the closure of transverse-compatible normals has dimension at most one: the rank obstruction is open and nonempty in the regular chart and its complement, including chart boundaries, is proper. The two witnesses need not lie on different components. No conclusion is made about components not containing a witness, rank-expanding response fibres, zero-product limits, or the metric.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent.py) · [Sign-free rank receipt](p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent-20261202.json).
