# Strict fourform 330: scalar-positive degree-eight symbol

## Scoped theorem

In the fixed split null frame, there is an explicit Spin(9)-singlet source \(A_8\in\Lambda^4V\otimes\Lambda^8S\) such that
\[
P_{320}\partial_\theta A_8=0,\qquad L_{330}A_8\ne0.
\]
Here \(P_{320}\) is the gamma-traceless vector-spinor projection of the first \(D\) derivative. This is a **zero-momentum leading-symbol result**, not a regular nonzero-null solution or a physical quotient.

## Exact witness

The [28-term coefficient receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_selected_difference.json), SHA-256 89b7d602f9ad8c602d74423089df7c7310e27351fa11ce4ad50d1b96606c276b, combines four external/Clifford blocks: \(k=3,84_p\) (3 terms), \(k=4,126\) (13), \(k=4,36\) (9), and \(k=5,84_n\) (3). It gives 4,179,632 combined abstract integer records and 24,411,536 Hodge-paired physical records.

Spin(9) invariance follows from weight zero and annihilation by all four positive simple roots. The [combined abstract Lie receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_abstract_lie_bind.json), SHA 1e4b1d56a2ea2d22cbf88cf045a1bca4e7093d1d9af869f2e1d43f8900ab9231, checks every combined source record in all four blocks under each root, with zero residual and active single-record mutations. The [independent covariance audit](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_source_covariance_independent_audit.json), SHA 14dc1a8fe690658fee8536461d2f5ee498e15b80ed280ceeef8630afc9bbd442, binds highest seeds, lowering paths, inverse external coevaluation, and corrected primal spinor transport \(RJ\). No brute-force 36-generator scan of all physical records was used.

The corrected physical ABI uses the Hodge-paired external index. The [independent source audit](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_full_source_abi_independent_audit.json), SHA 8031c8680d121e306d72c90eac4e70a7f1828599029b76ae3eceff3f206d889d, checks every abstract and physical record. The earlier unpaired-index calculation is invalid and retained only in its [rejection receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_unpaired_abi_rejection.json), SHA 22aefb2823cb10c3e2e0405182ddd083f29dfd1d265c04444e0d05a6e7d02e99.

The [primary full-symbol receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_full_symbol_receipt.json), SHA bcafaec411103dd253b8b0e03a643107eaccfdd33031c80447ba23e79943fe3a, and [independent exact reduction](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_full_symbol_independent_audit.json), SHA 105f907375396f34d19c3655f3404bfac4a5e5418c410f1ef11cab91fd4e78d0, give zero on **every** target key at radical grades \(j=2,3,4,5\): respectively 2,844,160, 7,430,192, 7,430,192, and 2,844,160 keys. All other target grades vanish structurally because \(k=3,4,5\) maps only to \(j=k,k-1\). The [global integer bound](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_full_action_bound.json), SHA 1e00185bd95fa57dfa3c0830450a77391c02562f160d533b07331152ad6d24f7, bounds every accumulator below signed 64-bit overflow.

Direct \(L_{330}\) contraction gives scalar coordinates \((3{,}717{,}120,-50{,}181{,}120)\). The [independent scalar audit](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_scalar_independent_audit.json), SHA 46c99383ba61931ac2c257627bbefafbc1e57b07b95849ef6e1ca352851c40d9, scans all physical records. The [independent target audit](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_scalar_target_independent_audit.json), SHA 50befc5726d09e88c953edfe0e9146f3ee1021fcd10157c3ac21ed7eb9726a6a, certifies that the scalar target multiplicity is two. The [combined independent binder](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_28term_p0_independent_binder.json), SHA 520b16567e2be42f877b600e87706cc7847252e12e9807213577e1f447a6b581, binds source, covariance, full zero and scalar checks.

## Next gate and limits

A regular first momentum lift requires a degree-ten correction \(A_{10}\) with
\[
P_{320}\partial_\theta A_{10}=-P_{320}(C\!\not p\,\theta)A_8
\]
at degree nine. The [character/support preflight](../results/direct_splitting_fourform330_d1_20261031/theta10_lift_preflight.json), SHA c09a2eb1f866f23d635124bbc7d69f118a9a30453d3dcb1eefd1e808fd3ba495, gives 650 total degree-ten singlets and 660 degree-nine \(W_{320}\) singlets. The necessary radical blocks \(k=3,4,5,6\) have 444 source channels into 372 \(j=3,4,5\) target channels. An [exact 513-row momentum probe](../results/direct_splitting_fourform330_d1_20261031/theta9_residual_probe.json), SHA e64920444d9cd0c85bc024dc79e03f172e0b51c32d1d7b8fbf1418fdd775831b, finds 105 nonzero rows, including \((a,\alpha,m)=(7,1,2894069783)\mapsto30720i\). It proves only that a correction is needed, not whether one exists.

The first momentum lift, complete \(C_\sigma\) membership, intrinsic \(\widehat F\) scalar valuation, incoming odd-16 channels, and any physical quotient remain open.

### Bounded first-lift screens

The [independent one-coordinate momentum replay](../results/direct_splitting_fourform330_d1_20261031/theta9_one_coordinate_independent_audit.json), SHA 3755d68bc17cdc3af0208e2832c7e9f4a7ba4420d3e3ddb4cf0e53f279cf5107, reproduces \(+30720i\) from the gamma/projector matrices and all 24,411,536 physical source records. The [highest-weight size preflight](../results/direct_splitting_fourform330_d1_20261031/theta10_highest_size_preflight.json), SHA c27fc203102363e00d52ca3a2abcefad02d2c2d60ce42f02a1ad1c5b272d6db3, finds up to 76,888 weight columns and 3,075,520 possible sparse raising edges in one correction block, so no full exact Clebsch expansion has been launched.

The [quadratic multiplication gate](../results/direct_splitting_fourform330_d1_20261031/theta10_omega_gate.json), SHA 689851d847b7ee6dbd8b07937aa8b800944e60a047fc956af19f1d873aa9eb67, verifies that \(\Lambda^2(16\oplus16)\) has exactly one Spin(9)-invariant two-form \(\omega\), checks its 36 Cartesian Lie identities and a mutation, and tests \(A_{10}=\omega\wedge A_8\). Its projected derivative is zero on two target rows where the momentum residual is nonzero. This excludes only that one-dimensional multiplication ansatz, not the full 444-channel correction space.
