# Equal-zero deviations: single-slot exclusion and the collinear transverse constraint

Scope: fixed c=0, total and visible rank four, aligned original graphs (1,1), augmented ranks (3,3), and physical outer projection rank one on the kernel of the nonzero common middle covector. The two TN middle-probe deviations vanish. The common TN plane Q fills a pure outer probe plane rho. Let w denote the generator of the physical outer line, and normalize the transverse row to have middle graph amplitude one.

## Single active slot in the full physical projection is impossible

The pure outer slice requires the outer-channel middle probes to factor through the original graph with a common multiplier beta on each side. The two slot equations are separate, and the [partner-coefficient test](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.md) bounds each full slot projection by one dimension. If just one slot is active, the transverse row can be made pure middle in physical coordinates by subtracting a lift of w. Its middle-channel outer reads then vanish. Consequently the two graph offsets have zero outer part modulo rho.

In the active slot write w with amplitudes a,b in the left and right graph lines. For ab nonzero, the two middle offsets beta are determined by the respective outer-channel read on w divided by a and b. Compare the two outer channels on the transverse row to their reversed partners. The common TN lift cancels because the reduced TN maps are exchanged; the made-pure physical middle contributes a known fixed difference. Multiply this difference by ab to clear the middle offsets' denominators. Denote the resulting two rows by F0,F2. Both belong to rho, as do the paired middle-to-outer reads hL,hR on w.

The 3-minors of the four-row matrix (hL,hR,F0,F2) give a necessary condition. In the interior the exact saturated ideal pins b/a to the two nonzero roots of 18216 r² − 39949 r + 18216, and pins the graph line uniquely for each root and choice of slot. The graph infinity ideal is the unit ideal on each interior slot chart. At an amplitude axis the partner graph vanishes on w, so its old outer-channel middle read must vanish literally. Each of the four axis choices gives one finite rational graph value; none survives at infinity. The checker identifies each surviving projected line with the corresponding slot of an archived pure-profile frame. The two reads hL,hR are independent at every such point by a unit two-minor. They span the same response plane as that full frame, so this pins rho and Q even though the other physical slot is absent. The archived [Q-only rank obstruction](six-rank-four-outer-one-zero-pinned-tn-no-20261202.md) depends only on that rho and Q, not on the presence of a second slot or a transverse lift. It excludes all these single-slot points.

## Collinear reads with both full slots active force a pure physical middle transverse row

Both active full slots pin their formal direct sum E to a pure-profile frame. On E the middle-to-outer maps are injective and exchange under slot reversal. Thus collinearity on w means w has amplitudes (a,b,εb,εa) for ε=±1. In particular w is nonzero in both slots. Write u for the physical transverse row after subtracting a multiple of w to eliminate its first slot. Its outer projection is tau times the last slot of w, with arbitrary tau at the outset.

Set h=hL, so hR=εh. Let vL,vR be the two middle-to-outer reads of the last slot of w, both independent of h. As in the single-slot case compare the outer channels at u in reversed order. The corrected baseline differences agree on the physical outer slots and on TN. The constant differences F0,F2 on the pure physical middle row, including the normalized middle graph offsets, are in h on both sign branches at every exact graph point. The remaining paired equations modulo rho are therefore

    tau² (εa) vR = 0,       tau² (εb) vL = 0.

At least one coefficient is nonzero. If tau is nonzero, rho must contain the corresponding v as well as h, so rho is the archived response plane. The same Q-only obstruction excludes that. Thus tau=0 and rho cannot equal the archived response plane. This leaves the signed collinear cases with a pure physical middle transverse row and a still-variable pure outer plane containing h. The result constrains physical projection only; it does not set any TN shifts to zero or claim a lift.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_one_zero_profiles.py) · [Receipt](p05_doublet_carrier_rank4_aligned_outer_one_zero_profiles-20261202.json).
