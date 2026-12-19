# Full polynomial rank-120 image filter at unit momentum

**Status:** exact operator-scope correction. This note does not establish a new selector exclusion, a source survivor, or an off-shell construction.

The polynomial image operator used for the rank-120 carrier is

\[
F_{\rm hat}=660E_6-135135HA,\qquad F_{\rm hat}|_{s=1}=E_6(q)(A+660).
\]

Here \(q\) has integer unit-Fock charges from \(-8\) to \(8\), and
\[
E_6(q)=q^2\prod_{m\in\{1,2,3,4,5,7,8\}}(q^2-m^2).
\]
Thus \(E_6(q)\) vanishes on every charge sector except \(|q|=6\), where it equals \(87,178,291,200\). This is the factor-removed polynomial operator from the [mass-shell proof](../../adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md), not the original \(F_{120}=s^4F_{\rm hat}\).

The [complete unit-Fock audit](../../../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json), SHA `aace1f4df210680fbf841a19d44e4e8ca17f926acbd9cf9c8b9ea08de5210758`, checks all 3,140,062 saved PBW matrix cells against both expressions for \(F_{\rm hat}|_{s=1}\). Exactly 720 nonzero entries survive, all at \(|q|=6\). The unfiltered matrix \(A+660\) has 800,758 additional nonzero entries outside that sector. The earlier [absolute-charge scan](actual-image-curvature-fourform-selector-fhat-absolute-charge-blocks.json) correctly records those entries but labels the unfiltered numerator “Fhat”; its off-charge rows are not rows of the polynomial rank-120 operator.

## Two immediate downstream corrections

1. The [grade-ten all-charge image claim](actual-image-curvature-fourform-grade10-allcharge-image-scope-correction-20261101.md) uses a nonzero eight-by-eight minor at **sparse cell indices** \(0,2,3,6,7,22,38,90\), not Fock state masks. Decoding the saved longitudinal weight-block layout gives output masks \(43694,44778,60078,43758,43758,44010,43710,43756\), with charges \(1,-2,2,0,0,0,2,-1\). Every corresponding row of the actual \(F_{\rm hat}|_{s=1}\) is zero. The minor certifies the **unfiltered numerator** on the saved source span, not rank eight of the polynomial image. The older charge-six result must be re-evaluated with its independent source and selector dependencies before any exclusion is reinstated.

2. The [grade-twelve height-seven two-row reduction](actual-image-curvature-fourform-grade12-h7-two-row-full-output-necessary-20261101.md) uses outputs \(32771\) and \(296\), both of charge \(-1\). Both rows vanish identically for the actual \(F_{\rm hat}|_{s=1}\). Its asserted \(3\to1\) necessary reduction is therefore **not certified for the rank-120 image operator**, regardless of the correctness of the source, rotor and ambient arithmetic for \(A+660\). Earlier gates and later downstream claims need a separate dependency audit; this does not assert a three-dimensional true-selector survivor.

The later [grade-twelve complete-selector exclusion](actual-image-curvature-fourform-grade12-complete-ambient-selector-obstruction-20261101.md) explicitly depends on that \(3\to1\) step and ends with an output-\(2\) row, also at absolute charge one. Its claimed zero-source conclusion is therefore **not established by that proof chain** for the polynomial rank-120 image. This does not decide whether a different charge-six selector row can exclude the family.

The correction is specifically at normalized generic nonnull momentum. It does not replace the intrinsic generic-null DVR calculation, where formation of the image lattice before specialization remains essential. It also does not invalidate a result proved by source-zero identities or by charge-six rows without the unfiltered off-charge shortcut. Those results must be checked individually rather than reclassified from their titles.

The [independent witness-cell charge decoder](actual-image-full-polynomial-filter-witness-charge-audit-v1.json), SHA `8040e90878de48bcda3497aea937a56eefbce2494e54031f8d926c12213d655c`, reconstructs all 1,639,960 longitudinal weight-block cells from the pinned unit-Fock basis and CUDA weight rule. It recovers the two published vacuum anchors \(866998\mapsto6\) and \(866999\mapsto9\), then verifies that all eight grade-ten minor rows and both grade-twelve literal outputs are outside charge six.
