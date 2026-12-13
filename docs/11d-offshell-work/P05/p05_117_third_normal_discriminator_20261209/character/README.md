# Third-normal character discriminator

The actual compact spin-label weights are the sixteen (±1,±1,±1,±1) in doubled B4 orthogonal coordinates. The integer checker enumerates distinct subsets, alternates the Weyl denominator over all 384 signed permutations with doubled ρ=(7,5,3,1), and independently reflects the shifted weights with Weyl signs. Exact Weyl dimensions re-sum to binom(16,k) in every degree.

| Clifford degree k | 1 | Harm₂ = 44 | Harm₄ | Harm₆ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 0 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 | 0 |
| 3 | 0 | 0 | 0 | 0 |
| 4 | 0 | 1 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 |
| 6 | 0 | 0 | 0 | 0 |

The log lists complete highest weights, not merely their dimensions or weight occurrences. Products of the actual SΠ alphabet have parity-twisted odd pieces Λ¹16·Π, Λ³16·Π, Λ⁵16·Π, corresponding to complementary true Clifford grades 15,13,11. Π is compact-invariant and even, so the compact character is unchanged and all these odd pieces are excluded for an even single-axis harmonic family. No bare Π is available from this filtration. With the same fixed input/detector count law, at third normal d−u=2k and k+u+n=3 imply at most six mixed replacements and even total directional degree, including scalar normalization as powers of the metric. At fixed radius the even angular types are Harm₀,₂,₄,₆; the common-frame filtered endomorphism therefore has the possible form a₃I+b₃K(v). This is a dimension bound, not detection of b₃.

## Universal maximal-left-rail reduction

The signed H pairing of the active spin labels is the anti-diagonal form H_{i,15−i}=h_i in the actual raw basis. For the common up/down F_v=A(v), verified exactly in rail.rs on every axis and every polarization,
`A(v)^T H=H A(v)`, hence `A(v)^T H A(v)=q(v)H`.
The relabeling and signs of the down rail are absorbed in axis-independent coefficients as in the preceding four-rail audit. Pure true grade six has no allowed angular channel and is orthogonal to K in the ordinary trace. Any contribution to grade four from six left rails uses exactly one Clifford contraction. Its factor is q(v) times an axis-independent H entry. On the fixed orbit q(v) is constant, and the remaining four-rail trace integrated against co-rotating K is the invariant alternating 4-form on one spin 16. Its invariant space is zero, so all six-left-rail contributions to this STF coefficient vanish. Overall signs from the six parity factors and the contraction position do not affect the conclusion.

Likewise four left rails times an independent factor proportional only to q have the previous zero. What remains in a genuine third-order nonzero test is four left rails with *two extra directional factors* in the lambda or right multiplicity operations. The angular functional then has an extra symmetric pair of vector slots. One cannot replace that pair by its scalar trace before integrating: the invariant space of Λ⁴(16)*⊗Sym²(9) has dimension one, furnished by the 44×44 pairing. The previous invariant-4-form vanishing therefore does not by itself kill this mixed contribution. If implementing a co-rotating trace integral with K, allow moments through degree eight; no nine-axis shortcut is implied. All reductions require the same genuine compact-scalar input, compensated multiplicity projection and common-frame covariance as the second-normal audit.

## Signed test, no production

Use the existing calibrated K(v) on the physical radius along the raw Γ0 direction, with K[6,9]=−2 (out,in) in the archived left masks. Read only the third-order fixed-axis (6,9) contrast with the above maximal-left and metric-scalar eliminations; it gives −2b₃ with the scalar automatically absent. Equivalently use the backup difference (0,0)−(192,192), giving +b₃. The signed opposite superadjoint on normalized pure grade k is (±i)^k because the super and antisymmetrizer reversals cancel. Thus grade four is self-adjoint (grade six would be anti-adjoint but is absent), and axis reversal preserves K. With the sealed same-section opposite reconstruction and the already vanishing lower trace-free terms, the order-three opposite-product contrast at (6,9) is −4b₃ up to the established common pairing identification. Scalar Gram continuations at lower orders do not change that trace-free contrast. This is the minimal signed discriminator, not an assertion of its value. No third-normal scalar, seed or physical panel was run.

Reproduce character with rustc --edition=2021 -O check.rs -o check; ./check. Reproduce metric contraction with rustc --edition=2021 -O rail.rs -o rail; ./rail PINNED_SQPGATE1.
