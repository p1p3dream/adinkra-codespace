# Audit correction: canonical radical two-form variance

Date: 2026-10-31. The first audit of the [canonical source receipt](../results/direct_splitting_grade14_canonical_k9n2_20261031/receipt.json), SHA-256 `36610ab65591c208ed983131f22aff42b9d92c39d1f2c5347a1f33768261356e`, verified rank and covariance in the *lower-spinor* representation. It did **not** verify covariance in the actual Clifford (D)-label representation. Its earlier conclusion that the displayed (\Sigma H^{-1}) columns span (K_{9,N=2}) was wrong and must not be used for the scalar contraction. See the [corrected dual-variance audit](degree14-vector-canonical-k9n2-dual-variance-audit-20261031.md).

The original numerical checks remain true for the representation they tested: its 36 bivectors have Gram matrix (8I_{36}), and its nine columns have Gram matrix (224I_9). Neither rank certificate fixes the variance mismatch. No scalar-retention conclusion follows from the original source.
