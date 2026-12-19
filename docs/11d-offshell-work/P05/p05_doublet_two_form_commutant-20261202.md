# The old two-form projection alone leaves no charge idempotent

2 December 2026. Test a different smaller embedding before trying to lift any projector. On the full signed \(32|32\) ordinary wave at the common reference momentum, the even commutant of the eight transported charge operators is \(\mathrm{Mat}_4(\mathbb C)\), in the [four-vacuum Fock coordinates](p05_doublet_projector_commutant-20261202.md). Impose just \([P_B,T]=0\), where \(T\) is the ordinary external two-form projection. The solution space is \(\mathbb C I_4\), so its only idempotents are zero and identity.

The test uses \(T=1-S-V\) on the full even wave, with \(S,V\) the already specified old scalar and one-form projections. The signed space has no three-external-index bosons, so this complement is exactly the required two-form projection. This does not measure its rank on either \(16|16\) block or reconstruct those orbit bases. On the 16 multiplicity matrix units the commutator equation has rank 15: the pinned \(15\times15\) minor has determinant \(1/8192\) and the scalar identity is explicitly null. Thus no smaller charge-compatible projector survives even this necessary condition. There is no need to choose a different combination of the four Clifford copies or try a polynomial lift.

The earlier one-form result is distinct and stronger in one respect: its full multiplicity-matrix span excludes even a proper common invariant image without a charge-invariant complementary kernel. The present result answers the requested two-form-only idempotent test. The timelike quotient and regularity scope is the one in the [old projection analysis](six-completed-form-projection-20261202.md). Retain the full signed \(32|32\) **physical** target for regular covariant work on the unchanged old gauge/Euler complex. No larger-resolution or singular-projector case is excluded.

[Exact receipt](p05_doublet_two_form_commutant-20261202.json): 31f8e8b4dfcdac96a93194bc018b7fed77dc436905373067ba337fab37bccf66. Replay:

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_two_form_commutant.py
