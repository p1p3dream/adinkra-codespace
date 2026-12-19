# Neither-pure (2,2): one fixed six-row minor cuts each detected H surface

Scope: the regular H normal chart with invertible joined graph and fixed unit normalizations. This supplies a characteristic-zero test of the amplitude relaxation on the components through the two certified H points. It neither identifies all H components nor concludes that the lower-rank correction chart is empty.

Use the exact amplitude factorizations M_sL=B_L lambda_L and M_sR=B_R lambda_R to form the 12×6 relaxed matrix

    E = [B_L B_R M_tL M_tR].

The unknowns on the first four columns are the two amplitude-weighted offset coefficients on each side. The last two are the actual deviation scales. A nonzero-product transverse lift makes E lose column rank.

## A fixed maximal minor, not a pivot chosen anew at each point

Take the first four rows to be the four H TN equations and take the same first pinned outer normal for both middle generators as rows five and six. On those six fixed rows write

    T = [ U  V ; W  Z ],   U of size 4×4,
    C = det(U) Z − W adj(U) V.

The checker verifies the exact block elimination identity. Taking determinants gives det C=det U det T. Thus the first six rows already give a characteristic-zero unit obstruction on their two-pivot open. More intrinsically, det T itself is a fixed rational equation over Q(i) on the normal profile chart; clearing the recorded H chart units gives a polynomial equation. Every regular transverse lift must satisfy it even if U is singular.

The saved exact algebraic H points have the following unit values at their specified split place:

| Normal-root residue | det U | det C | det T |
| --- | ---: | ---: | ---: |
| (2,6,10,5) | 5 | 7 | 4 |
| (3,10,12,6) | 9 | 9 | 1 |

These are evaluations of a **new fixed maximal minor**, not a rerun of the H construction or transverse solve. They certify that the same characteristic-zero determinant function is nonzero on every feasible surface component through either smooth H point. Its vanishing locus has dimension at most one on each such component, and this bound now uses one normal for both middle generators rather than an augmented 17-minor. The relaxation is therefore not identically deficient on those components. This does not decide components not reached by the certified points.

## The actual rank-one correction test

On the open where the four H amplitude rows form an invertible U, keep all eight correction rows after quotienting by the amplitude block. If the two columns are nonzero and proportional, their fixed ratio determines t_R=r t_L; one nonzero column and one zero column cannot have both deviation scales nonzero. Normalize t_L=1, so reciprocity forces s_L=r omega, s_R=omega.

Solve the first four H equations once for the relaxed vector u from M_tL+r M_tR. Actual amplitude compatibility additionally requires

    u = omega (r lambda_L, lambda_R).

On a unit entry of the vector on the right this gives omega, and all remaining proportionality rows and its nonvanishing must be retained. If that vector is zero the amplitude fibre can expand. This is the exact remaining scale test on this rank-one correction chart, not a computed dimension bound there. Any survivor must still pass the pinned paired-target and TN-kernel equations before recovery of common shifts. Other U pivots, rank-zero correction, and response expansions are separate. No metric is used.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank6_chart.py) · [Fixed maximal-minor receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank6_chart-20261202.json).
