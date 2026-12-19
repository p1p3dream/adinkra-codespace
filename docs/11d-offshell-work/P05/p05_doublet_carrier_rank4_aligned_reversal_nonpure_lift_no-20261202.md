# P05: The omitted middle readouts exclude reciprocal rank-two projected profiles

Scope: total and visible rank four, fixed c=0, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned middle, outer projection rank two over its kernel, and response ranks (2,2). Assume the slot-split outer plane E is reciprocal and its projected graph-plus-middle profile has rank two. The contradiction is at the six-probe lift, before any metric or restricted-core fit.

## Restore the actual middle readout

The [slot atlas](p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.md) shows that an additional transverse outer direction requires projected profile rank one. Thus here the full physical outer projection equals E. A transverse row may be chosen pure physical middle. Its middle channel has graph amplitude one and zero outer probe response. Therefore the outer response of every channel row on either side lies in the common probe plane R.

Write R0,R1 for the responses of the two fixed slot generators on the first side. The other side exchanges them. By the [signed TN condition](p05_doublet_carrier_rank4_aligned_reversal_probe-20261202.md), the shared pure-outer line from TN is h = R0 + epsilon R1, where epsilon is +1 or -1. Fix a linear functional l on R with l(R0) = -epsilon and l(R1) = 1.

In each slot chart the two projected profiles have the same nonzero graph-zero middle direction v after a choice of sign. Let beta_i be a graph-normalized representative. For any channel row with graph amplitude alpha, outer probes o, and two middle probes m, actual lift compatibility requires

    m = alpha beta_i + v (alpha eta_i + c_i l(o)).

Indeed the graph-zero slice projects isomorphically to R, and its middle map vanishes on h. Rank two of the projected graph-plus-middle profile makes c_i nonzero. Define s_i = 1/c_i and f_i = eta_i/c_i. If the actual middle readout on a row is alpha beta_i + v e, then the equation now imposed is l(o) = s_i e - f_i alpha; outer containment alone did not test it.

## The partner differences contradict the invisible transfer

Compare first-left with last-right and last-left with first-right on the two lifted rows spanning E. The common TN lift terms cancel by the literal channel swap. After eliminating the invisible pair, the fixed physical-outer contribution H is zero in both outer channels. Thus the paired differences arise only from the middle-channel values c_i v l(R_j). Those values have second-row-to-first-row ratio -epsilon on both sides, so each paired difference on the second slot row equals -epsilon times the first.

Apply l and substitute the actual outer-channel middle reads above. The two scalar equations force s_right = epsilon s_left, including each singleton slot axis. For example in the interior chart (1,r),(r,1), the two pair equations combine with multipliers -r and epsilon. Since both slopes are nonzero, c_right = epsilon c_left.

But the raw paired outer difference on the first slot is then a nonzero scalar times

    v (D_left,a + D_right,opposite(a))

on each paired channel, where D are the literal coefficients after eliminating the invisible pair. Both differences must lie in R. The checker tests this by wedging both rows with R0 and R1. The ideal of their joint residuals is exactly the ideal of v on every graph and slot patch, including both slot axes and graph infinity. Hence both can lie in R only if v = 0, contradicting the rank-two projected profile.

No particular TN shift, reciprocal root, or metric was selected. This excludes all signed reciprocal projected pairs on the singular aligned graph quartic, because the [singular profile resultant](p05_doublet_carrier_rank4_aligned_reversal_probe-20261202.md) excludes a rank-one projected profile there. It also excludes the rank-two-profile reciprocal branch at regular graph coordinates. Regular reciprocal cases with a rank-one projected profile and non-pure full slices, and the singular non-reversal chart, remain separate.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_reversal_nonpure_lift_no.py) · [Chart identities and ideal certificate](p05_doublet_carrier_rank4_aligned_reversal_nonpure_lift_no-20261202.json).
