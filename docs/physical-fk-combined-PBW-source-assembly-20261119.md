# Executable combined F and K for the auxiliary-extended source

19 November 2026. The source is (H_{320}oplusPsioplusmathcal U_{1760}), not the frozen source. The 77-column result retains its separate scope.

## One exact operator bundle

The native emitter now consumes each of the 2,081 source columns in the same ordered derivative and formal momentum algebra. It emits

```text
F = (Riemann(h), G4, Rarita(psi), primitive descendant curvature)
```

and the ordinary source gauge columns. The matter block uses the same literal (A_3) in the four-form and in the spinorial descendant split. The ordinary Riemann operator is applied to the typed Eq. (25) metric, not inferred from the three-form or gravitino response.

The [strict A3 plan](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/strict-A3-formal-plan.json) binds all 45,705 contraction records for the 165 components to the earlier gauge proof. Its scalar is in the legacy normalization. In the combined emitter, (Psi_{m legacy}=(11i/2)Psi_{m metric}): the old gauge packet used (11q_b) for the scaled vector gauge, with (q=ip/2), while the metric source uses (p_b) at that same scale. Omitting this conversion breaks strict A3 invariance. The native replay verifies the converted normalization, rather than assuming that the two notations for the scalar are interchangeable.

The [curvature assembly receipt](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/combined-PBW-F-assembly-v2.json) checks all 6,720 typed metric coefficients and the complete corrected descendant on the scale and a spinor two-form source column. The scale column gives 854,016 nonzero terms in the exact reconstructed descendant, all equal on both sides; the two-form column gives 47,520. All three matter Bianchi identities pass. Independent [frame-matter controls](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/combined-PBW-H-A3-check.json) match the archived highest exterior coefficients on four differently typed frame source probes. Those are verification probes of one general emitter, not a claim that every column was separately exported.

## Exact gauge and gauge-for-gauge

The callable gauge output has 98 ordinary parameters followed by eleven source-resolution parameters. Their order is vector 11, two-form 55, spinor 32, and one-form 11. The last group implements (Bmapsto B-pwedge v), not another physical gauge symmetry. The native test reconstructs all 3,872 raw PBW frame variations from the free gamma-traceless coordinates and verifies the 121 exact metric-gradient coefficients for the eleven vector columns. The one-form source-resolution columns cancel the form-exact parameters identically. The existing complete 55-form and 32-spinor PBW checks apply to the unchanged matter part of the assembled gauge operator.

Independently, the [4090 all-row gauge seal](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/full-A3-gauge-gpu/gauge-seal.json) checks **75,289,830** exact coefficients of the three-form vector-gauge variation. It covers all 165 target components and eleven parameters. All coefficients vanish. Normal and repeat outputs agree; memcheck and synccheck also agree with zero errors. Changing the scalar gauge sign produces 29,139 nonzero coefficients, affecting all 165 components. Device time was about 299 milliseconds, excluding build, transport and certificate assembly.

Since the vector variation of (A_3) vanishes and its connection component is zero, the vector variation of its gravitino and primitive descendants vanishes too. The form and spinor columns produce the independently checked ordinary target gradients. Thus the **new declared bundle** implements (FK=0) as a literal polynomial composition, not merely on the mass shell. This does not prove that the displayed (K) generates every curvature-invisible source direction.

## Which additional bands are necessary in this architecture?

On the fixed leading (A_U) readout, a weight-one lift of the two-form gauge parameter into the two nontrace spinor two-form bands consists of their two Clifford projections with undetermined coefficients. The [exact response minor](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/ordinary-form-gauge-minimal-bands.json) has determinant (-7i/495). The independently verified literal target arrow therefore requires the unique coefficients (25/28) and (11/8), both nonzero. The 1408 and 320 bands are both needed in this architecture. Higher-order terms cannot change this leading weight.

The remaining 32 trace coordinates are needed for the **independent ordinary spinor gauge arrow**. At the required order its lift into the matter source must be algebraic. There is no intertwiner from the gauge spinor into either nontrace band, while (W^2epsilon/4) in the trace band gives exactly (pepsilon) and no three-form or primitive variation. The source metric and scalar cannot supply the missing gamma-traceless response by the all-weights gauge obstruction. This is not a lower bound over other representations or changed extraction maps. In particular, asking only for zero curvature on a combined form gauge is weaker than asking for both independent literal ordinary arrows.

## Reproduction and boundary

```text
cargo run --bin adinkra-codespace -- adynkra-11d-trace-compensated-column PLAN F 321
cargo run --bin adinkra-codespace -- adynkra-11d-trace-compensated-column PLAN K 66
```

`PLAN` is the archived `strict-A3-formal-plan.bin`. An optional last path writes exact coefficient records in NDJSON; otherwise the command prints only a size summary. This is a unified source-level construction for the auxiliary-extended model. An off-shell finite auxiliary multiplet or action is still unproved, and none of this supplies the missing (F,K) on the frozen source.

The [complete low-weight kernel and higher-order obstruction](physical-fk-combined-lowest-gauge-kernel-20261119.md) resolves the scope of the ordinary gauge columns. They account for exactly all invisible variations at the first three aligned PBW weights. They cannot account for the entire curvature kernel: even a restricted fraction-field pure-matter calculation with three exterior derivatives gives at least 762,590 nongauge directions. Clearing central denominators gives genuine polynomial nongauge directions. This stronger result concerns the changed source and the combined curvature readout, not the frozen 77-column family.
