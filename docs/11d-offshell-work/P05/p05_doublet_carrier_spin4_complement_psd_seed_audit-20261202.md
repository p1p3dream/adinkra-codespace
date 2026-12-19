# P05: Independent literal audit of the supplied PSD rank-two seed

This audit uses the supplied 60-coordinate seed unchanged. It verifies the literal detector maps, the partner core encoding, the nonvanishing conditions, and the common signature allocation. It does **not** prove a root exists.

For each detector, the checker reconstructs the baseline and the transfer from the sealed joint transfer, without using the search generator. It matches all 600 nonzero coefficients of the literal \(H_{33}\)-to-detector map against the archived three congruence factors of weights \(4,2,4\). The detector matrix is identical to the one obtained by the exact Schur factors. After the \(A,B,C,A\) embedding, the two literal maps are related by the top-block row swap for every embedded Hermitian input. In core coordinates, the second detector reverses Kraus channel positions 0 and 2 and negates channel 1. The same signed permutation must be applied to \(z\), not just to the core.

Treating the supplied decimal coordinates as exact rationals, the largest Gaussian entry-sum residual in \(C-zz^\dagger\) is less than \(9.83\times10^{-14}\) for both detectors. This is a residual bound, not a root certificate. In the real coordinate box of radius \(10^{-8}\), the exact lower bounds on a \(2\times2\) minor of \(U\) and on a component of \(z\) exceed 467 and 0.657 respectively. Thus any certified root in that box has \(H_{33}\) of rank two and \(zz^\dagger\) of rank one.

With \(J=I_2\) and a positive rank-one core, exact Schur congruence gives each detector inertia \((9+1-6,5,5)=(4,5,5)\), hence rank nine **conditional on the root certificate**. There are exactly 1,728 common \(c=0\) allocations with both tensor signatures \((4,5)\) and at least two positive \((3,3)\) copies. One positive multiplicity vector is \((14,4,8,4,4,2,4)\) in the pinned isotype order.

No new search, root promotion, or full tensor claim was made.

[Exact audit checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_psd_seed_audit.py) · [Audit receipt](p05_doublet_carrier_spin4_complement_psd_seed_audit-20261202.json) · [Supplied seed](p05_doublet_carrier_spin4_complement_psd_seed_audit_seed-20261202.json).
