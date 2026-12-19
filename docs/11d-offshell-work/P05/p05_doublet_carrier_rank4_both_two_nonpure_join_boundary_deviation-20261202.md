# Neither-pure (2,2): the final eight rational joined-graph boundaries cannot deform

Scope: the eight joined-rank-three rational residues at the split prime 13 left by the [graph-pivot screen](p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.md), retaining the good response and middle-normal pivots. This is an exact local exclusion, including ramified extensions. It is not a global exclusion of the off-diagonal complex locus.

The [reversal certificate](p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_reversal-20261202.md) forces every exact lift at these residues to satisfy

    n_R = sigma n_L,    h_R = h_L = h,
    Gamma_R = −epsilon Gamma_L,
    s_R = epsilon s_L,    t_R = epsilon t_L.

Use that exact symmetry rather than extrapolating the previously vanishing congruence digits.

## A necessary equation that isolates the deviation scale

Define the linear profile map L_epsilon on a four-entry response row v by applying all four outer graph-plus-middle normals to the physical row (v,epsilon v)J. The common response satisfies L_epsilon(h)=0, since that physical row is a linear combination of the two actual H basis rows.

If transverse rows exist, the [pinned transverse equations](p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.md) require

    u(m) = (m Gamma_L, epsilon m Gamma_L) J

for every middle row m: this follows from Gamma_R=−epsilon Gamma_L and mu=−I. Hence both rows of Gamma_L lie in ker L_epsilon. This deduction holds for the unnormalized offsets as well, with the common scale sign used on both middle generators.

Let e0=(h,0)J and e1=(0,h)J be the canonical physical H rows. In common channel order, the right outer target on e0 is epsilon times the left outer target on e1, by the literal reversal. Equality of the common TN target on the two tensors therefore makes the left outer target on e0−epsilon e1 vanish. In left outer channel j the resulting equation is

    t_L z_L D_Lj
      = g_Lj(e0−epsilon e1) Gamma_L
        + s_L (M_Lj(e0−epsilon e1) k_L) h.

The deviation term has precisely this coefficient because the left middle deviation is t_L z_L on e0 and zero on e1. Applying L_epsilon kills both terms on the right. Thus an actual transverse lift must satisfy

    t_L L_epsilon(z_L D_Lj) = 0

for each outer channel. No graph inverse, normalization square root, or marginal TN fit is used in this equation.

## The eight unit residuals

The checker evaluates the literal L_epsilon on the correction rows in the eight certified residue charts. The first outer channel's first normal evaluation is respectively 2, 4, 2, 7, 7, 3, 6, 7 modulo 13. The deviation and response pivots used to form these evaluations are units, so the corresponding function is nonzero over every characteristic-zero deformation with that residue. Therefore t_L=0 exactly, and reversal gives t_R=0. This contradicts the required nonzero product. The conclusion is independent of how small the scales might be before normalization, and does not rely on a finite 13-adic precision.

Combined with the previous graph-rank-drop test, this excludes all 4,171 rational joined-rank-three reductions with good response and middle pivots. Together with the regular graph test, there is no off-diagonal transverse lift reducing to a rational normal pair at this prime with those response and middle pivots. The 226 response-rank exceptions, zero middle normal reductions, and non-rational residue fields remain outside this result. No metric fit is used.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_deviation.py) · [Deviation obstruction receipt](p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_deviation-20261202.json).
