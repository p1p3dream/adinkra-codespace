# Physical F/K: vector-gauge variance gate

Date: 19 November 2026. Scope: the frozen gauge-fixed Eq. (25) metric and conditional Eq. (40) four-form, in the current Cartesian Majorana/PBW convention.

The [source-domain audit](physical-fk-source-domain-gate-20261119.md) found that the Eq. (25) geometry needs an independent scale input. The direct vector parameter trial now tests whether a scale variation can complete the map `delta H_hat = P_320 D Xi`. Here `Xi` is a vector superfield and `p_a` are the formal momentum variables.

## Frozen projector

The scale-free trial does not generally give a component diffeomorphism. More strongly, for `Xi^1=1` and `p=e1`, the exterior-degree-zero coefficient of `R_0101 + R_1212` is **4/11**, independent of the choice of scale variation. The corresponding transverse diagonal metric cells are `h_00` and `h_22`; their sum kills the scale contribution and is zero for every metric gauge variation at this momentum. Analogous controls apply to all ten spatial parameter directions.

For the time parameter alone, adding `delta Psi = -p_0 Xi^0/11` gives a pure metric gauge response. Even on this column, the conditional Eq. (40) curl is nonzero: the descending PBW coefficient of `p_0 D_16 D_0 Xi^0` in `(d Psi_[3])_0123` is **1/88**. The Rust regression checks both witnesses through the existing geometry and target-curvature functions.

## Relative spinor-variance control

Conjugating just the projector's mixed gamma factors by the charge matrix, while keeping the printed Eq. (25) stream fixed, and taking `delta Psi = sum_a p_a Xi^a/11`, makes all eleven trial metric columns match the component gauge map exactly. The exterior-degree-two metric terms vanish and all 7,986 metric momentum coefficients agree. This is evidence that relative spinor variance matters. It does **not** authorize replacing the projector in production: the entire derivative, frame, torsion, and source basis transport would have to agree. In this isolated trial the Eq. (40) coefficient becomes **-1/88**, not zero. Thus fixing this metric match alone cannot make the conditional four-form descend.

The [independent exact receipt](../results/fk_eq40_20261031/eq40-vector-gradient-leading-obstruction.json) replays byte-identically: SHA-256 `faadafd1eccf0c8dfa204fed9d7073db096bdb7a126d90558220ce485baf6b70`. Reproduce with `python3 scripts/fk/eq40_vector_gradient_leading_obstruction.py` and `cargo test --bin adinkra-codespace scale_completed_vector_gradient_curvature_audit`.

## Checklist implication

Neither trial supplies physical `K`. The exact next gate is a consistent spinor-variance dictionary across the projected frame and component extractions, together with a physical three-form extraction that descends. The bounded `p^3D^11` branch remains verified; full physical `F`, the target quotient, the decisive physical 77-column solve, and any survivor check remain open.
