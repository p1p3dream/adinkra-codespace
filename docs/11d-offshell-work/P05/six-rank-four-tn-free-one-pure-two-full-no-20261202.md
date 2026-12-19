# No TN-free one-pure lift when both pure-side slot readouts on E have rank two

Scope: fixed c=0, full visible rank four, original graphs (2,2), middle rank two, TN-free. Exactly one graph-zero probe line is pure outer. Assume the pure tensor's two outer slots each give a rank-two graph-plus-middle read on the two-dimensional middle kernel E. This excludes both choices of pure tensor. Ranks on the full field plane or just on physical coordinates are not substitutes for these readout ranks.

## Remove all pivot and infinity exceptions

Use the notation of the [paired outer divisor](six-rank-four-tn-free-one-pure-outer-divisor-20261202.md). Put d=det T for T=[P G], let R be the **bottom two rows of adj(T)**, and write Y=s α k−t B. Both graph offsets are free in the equations O=G γ+Y=P γp+λh for the common corrected TN output on E. Multiplication gives the exact identity

    d O = G (R λ) h + (d I − G R) Y.

This needs no inverse of T. Projecting each generator's two channel outputs against the TN right kernel gives the same four-square C, now directly on (R λ,s,−t). When the selected middle component of the deviation z is nonzero, s and t are nonzero, so det C=0 is necessary even at d=0. When the selected component vanishes, the determinant still vanishes: if z=0 the correction column is zero; otherwise the partner normal equation makes the selected middle column a linear combination of G, which is annihilated by dI−GR. This also covers a zero selected adjugate column.

Build this necessary determinant twice, with different partner adjugate columns and different middle entries. On the finite chart the exact gcd of the two u-resultants is the archived monic degree-28 polynomial e in each orientation. On either single-infinity chart the profile and the two determinants have constant gcd; the double-infinity corner is not on the profile. Thus none of the extra chart or graph-pivot fibres survives outside e. [Global checker](../../../scripts/offshell11/p05_six_rank_four_tn_free_one_pure_two_full_no.py) · [Boundary and gcd receipt](six-rank-four-tn-free-one-pure-two-full-no-20261202.json).

## What passes on E

Each of the 28 u roots has exactly one v satisfying the first outer determinant and the profile f. Indeed e divides the characteristic-zero resultant, has simple roots and is coprime to the residual cofactor; both roots of the quadratic f in v are finite and distinct there. If both v values were common roots, the resultant would have a multiple zero. For the necessary unit and rank checks use the split prime 1009 with i=469. The monic e retains degree 28, with its derivative, cofactor, leading v coefficient and profile discriminant all coprime as required. At every place over this prime the normalized u and v are integral. The residue ideal (e,f,det C) has reduced basis e(u), v−v0(u), and length 28. Unit ideal tests on this **whole** algebra, not sample points, certify the two pivots and ranks below in characteristic zero.

C has rank three; the triples of columns obtained by deleting either scale column each have rank three. Its kernel line therefore has both scale entries nonzero. On this regular chart it can be scaled in exactly two ways over the complex numbers to satisfy the original reciprocal condition s t z_l=1. The graph offsets can be recovered since T is invertible, and the TN additions exist by the right-kernel condition. Thus the two rows over E pass this test. They are not full four-plane lifts.

## Why a transverse middle row cannot be added to both basis rows

At every one of these points each physical slot of a transverse row obeys two independent linear conditions (the pure opposite-slot normal and the partner profile normal). The two slot projections of E span the two allowed planes; this is checked by unit minors. Subtract an element of E to zero the first physical outer slot of a transverse row. Its last slot is now in the span of the last-slot parts of E. Its TN shift remains free.

Let V have rows the two pure-tensor middle-channel outer reads on those last-slot parts and then h. Physical middle and TN components themselves give zero in these four middle-channel outer probe entries. Consequently **both** rows of the pure graph-to-outer offset γp must belong to rowspan V: the pure middle input covers the two original graph coordinates and equality of outer reads is modulo h. This is a necessary condition using just the pure tensor.

Let L be the first two rows of adj(T). Then d γp equals L Y modulo h in each row. For each of the two rows append that row to V and take the four-determinant. This adds two homogeneous linear equations in the same coefficient vector as C, with zeros on its first two columns. The augmented six-by-four table has rank four over every residual point: the ideal of all its maximal minors together with the coordinate ideal is the unit ideal. The nonvanishing minor at each reduction lifts, since all denominators used are units. Thus neither normalization can extend to the two transverse middle generators. No metric comparison or fit was needed. [Scale and transverse checker](../../../scripts/offshell11/p05_six_rank_four_tn_free_transverse28_no.py) · [Rank receipt](six-rank-four-tn-free-transverse28-no-20261202.json).

The TN-free cases with a deficient pure-slot read on E or with neither probe line pure remain open. The TN-present programme is separate.
