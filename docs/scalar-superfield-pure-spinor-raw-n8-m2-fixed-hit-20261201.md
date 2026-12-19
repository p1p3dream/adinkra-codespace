# A single common-input extraction of the physical class in the raw \(N=8\) chart

1 December 2026. Same fixed nonzero null momentum, raw scalar superfield with the same level assignment, source singlets \(u_{44},u_{84}\), and actual polynomial pure-spinor target as the [paired hit](scalar-superfield-pure-spinor-raw-n8-m2-paired-hit-20261201.md). Unlike that result, this construction uses **one operator on the single common input \(u_{44}+u_{84}\)**. The extracted field is closed and is the previously certified physical field modulo the actual image of \(d_2\).

## Selecting the three new covariants

Use the [three-row residual detector](scalar-superfield-pure-spinor-raw-n8-m2-fixed-detector-20261201.json), which is rank-complete on the 26-dimensional actual invariant field panel. It annihilates the span of the fifteen existing fields at this input and actual incoming exacts, a 23-dimensional space. The reference physical field has residual \((1,0,0)\); the last two axes have independent closure residuals modulo the old closure span.

Tested contractions use fixed \(m=2\), nine exterior derivative slots, three commuting \(\lambda\) slots and the same momentum twice. The non-scalar rank-three and rank-four derivative bilinears and differing \(\lambda\) couplings were chosen before evaluation. The extensions of the archived \(X_8,X_7\) graphs replace a momentum leg by a metric edge to a new derivative bilinear, with its other vector indices contracted to specified mixed bilinears. The selected witnesses are:

| Contraction | Nonzero derivative words at the separating point | Residual rank after adjoining |
|---|---:|---:|
| \(S\) four-DD3 cycle with mixed leg | 56,522 | 1 |
| \(X_8\) extension by DD3, leg 3, attachments \(0,0\) | 61,402 | 2 |
| \(X_7\) extension by DD4, leg 3, attachments \(0,1,2\) | 153,520 | 3 |

Vertex numbers in the last two labels are zero-based. The [receipt](scalar-superfield-pure-spinor-raw-n8-m2-fixed-hit-20261201.json) gives the full graph data, the rational residuals and the tested order. The three vectors span the full residual space, so their span contains the desired physical axis. The contractions use a sparse join on shared vector-form indices, with an exterior bit-mask wedge and a sign restoring the original vertex order. Three nonzero coefficient words per selected graph were checked by independent derivative partitions.

## Recovering and verifying the common-input operator

Let \(L\) be the joined field matrix of the 15 previous and three new covariants at \(u_{44}+u_{84}\), \(C=d_3L\), and \(D\) the fixed actual polynomial \(d_2\) image in its 16-column gauge-parameter basis. The complete field and closure joins have ranks
\[
\operatorname{rank}[D,L]=26,\qquad \operatorname{rank}C=13,\qquad \operatorname{rank}D=12.
\]
The receipt specifies a rational coefficient vector \(c\) on the 18 listed covariants, a rational coefficient vector \(h\) on the actual degree-two polynomial basis, and the corresponding fields. With \(y\) the already certified non-exact physical representative, the exact equations checked are
\[
Lc+Dh=y,\qquad Cc=0,\qquad \operatorname{rank}[D,Lc]=13.
\]
The equality and closure use all 47 and 31 separating rows, respectively, in the actual polynomial quotient. This specifies the exact correction, not merely its value in an enlarged pointwise gauge space. Since all operator coefficients multiply the same \(u_{44}+u_{84}\), the nonzero operator/input coefficient tensor has rank one. No change of input between different terms is permitted or used.

This passes the common-input extraction test for the raw scalar in this fixed chart. It is not an off-shell completion, a gauge-compatible prepotential on the constrained source, a splitting theorem, or an extension of the nonlinear Einstein equations. The earlier all-ratio veto remains valid for its smaller fifteen-operator family.

Replay from the repository root:

    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_m2_fixed_hit.py

The new contractions used local sparse CPU arithmetic. No dense field panel, new gauge, GPU, or remote compute was used.

A separate exact-matrix checker verifies the saved operator, rank-one input, exact correction, and ranks without redoing the contraction sweep:

    python3 scripts/offshell11/verify_quartic_pure_spinor_raw_n8_m2_fixed_hit.py

The full construction and verification took 229.61 s on one local CPU core. Receipt SHA-256: 894b236952c917e96632110e7b5ced82364f402a769a3cb96fc25dbdcf401dd2.
