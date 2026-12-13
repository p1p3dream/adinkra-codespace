# Exact marked 10240 tensor-spinor atlas

This is a source chart, not a regularity or physical test. It realizes the first excited 128 as the Cartan component of V⊗1408. At extreme boost the pinned probe is ℓ tensored with the unit bottom probe, hence in raw normalized slots its sole coefficient is −1/2 at [6,2,6,15]. The coordinate order in the atlas is X1…X5,Y1…Y5,p, and each tensor tuple is [extra vector, increasing bivector pair, abstract spin mask]. The marked vector and spinor bridges are the previously checked native bridge with its original phase, not a new choice of spinor sign.

The source was split with the four distinct exact D5 quadratic Casimir eigenvalues and then by the signed center. The Casimir uses the Witt metric dual on both generator slots; the source tensor has three vector slots, so its central marking includes screen inversion on all three, as well as the spinor center. For each nonzero restriction a component was raised to its actual highest weight, with first nonzero coefficient normalized to +1. PBW elimination was confined to weights above the probe's required weights, and every recorded word is substituted back exactly in the marked tensor coordinates.

| Branch | Source epsilon relative to fifth doubled highest coordinate | Number of lowering words per chirality |
|---|---|---:|
| 144 | opposite sign | 1 |
| 560 | same sign | 4 |
| 720 | same sign | 5 |
| 3696 | opposite sign | 23 |

Use the atlas key (kind,source_last_weight), not source epsilon, to match the highest solver. The target geometry-center sign is a distinct mark. In marked-vstar.json each lowering-word record is [chronological zero-based simple roots,[real numerator,c numerator,denominator]], with integer strings and c²=−1. Coefficients, highest vectors and the pivot normalizations are in the declared good-prime integral model, with c→41224. The sum of all eight literal signed restrictands is checked against the original unit-normalized probe.

Run the release Rust executable with the existing vstar-native-eight.json bridge parent, pinned in the source to SHA-256 6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78. Optionally supply the archived SQPGATE1 device as second argument. The latter independent raw check tests zero Clifford trace on the bivector-spinor slots and the full signed source-center action on all eight transported projections, using the actual Γ(p), transverse inversion, and signed Witt swaps k↦−2ℓ and ℓ↦−k/2. The audited run emitted exactly the same marked-vstar.json. No seed or physical rows are accessed.
