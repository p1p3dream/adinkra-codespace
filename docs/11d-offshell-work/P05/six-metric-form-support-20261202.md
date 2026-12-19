# Which side of the metric/three-form split needs a new fermion response?

**Decision:** The geometric metric-connection attachment is excluded. Prioritize transformations which see the ordinary three-form independently of the old gravitino variation. A three-form-only source is not excluded merely because its metric restriction vanishes; its actual three-form rows still need to pass the joint test.

The [fixed attachment](p05_doublet_geometric_graph_support-20261202.md) has its own spinor gauge, and its diffeomorphism lift passes all 168 coefficient tests. But its variation on the signed quotient is minus the old metric contribution. On pure three-form inputs it is zero. Adding the old gravitino variation to the new variable makes its response look three-form-only, but on those same inputs it is then just a single common copy of the old response. That basis change cannot affect injectivity of the generated image.

Here is the exact test on both sides at pure time. For a restricted input U, form H=[f_i|U] from the fixed old maps and compute all maps to each of the two graded Clifford simples over the Gaussian rationals. Evaluate **all** odd component maps on the same independent columns of H. Their stacked rank measures whether they separate the generated fermion span, not just how many component maps exist. The [linear construction](six-new-fermion-support-20261202.md) allows arbitrary numbers of simple summands and uses no field equations.

| Inputs on which new rows vanish or form a common old-output graph | Input dim | Generated odd dim | Exact simple-map dimensions | Stacked odd rank | Stacked even rank |
|---|---:|---:|---|---:|---:|
| Pure metric | 12 | 64 | 28, 24 | 64 | 12 |
| Pure three-form | 32 | 80 | 6, 0 | 32 | 12 |

The pure three-form result sharpens the dimension-only ceiling of 48: the six admissible odd maps together separate only 32 of the 80 directions. The pure metric result is a positive control: stacking the solutions really is injective on all 12 inputs and all 64 generated outputs. This is only a one-sided realization of those restricted maps at one fibre, not a full supersymmetry or action test. In particular it does **not** rehabilitate the sheared geometric attachment, which has a common old-output graph on the failing three-form inputs.

For a new source compute its three-form arrow stack A on the common section and compare to H restricted to pure three-form inputs. If A annihilates ker H, reject it without trying a kinetic fit. If it does not, test the full augmented arrows and require the usual curvature spectrum; a rank gain is not sufficient. For a strictly three-form-only attachment, the [all-one-form exclusion](six-new-fermion-support-20261202.md) also requires a genuine new response on its scalar or two-form channels rather than just its external one-forms. This is a test on unchanged projected old maps and gauges, not a restriction on arbitrary alternative resolutions.

[Exact result](six-metric-form-support-20261202.json) and [checker](../../../scripts/offshell11/p05_six_metric_form_support.py).

**Independent review:** Proof and source inspection upheld both conclusions conditional on the archived exact ranks; the reviewer did not rerun the calculation. The metric maps separate every restricted input and generated output, not an invariant closed subsystem. On pure three-form inputs the common odd kernel has dimension 48. A common change of new-fermion coordinates cannot remove that kernel if it descends through both gauge quotients, as it does for the matching gradient gauges in the geometric attachment. This is not a lower bound of 48 new fields.

Following review, the wrapper now checks the complete recorded result for **each** sector before emitting the receipt, including both simple-map dimensions, both stacked ranks and the odd kernel dimension. A one-rank mutation in either sector is rejected.

The hardened local replay matched the archived JSON byte for byte (SHA-256 `0b9e497dc8173dfa7720790df2f64e35198798305b14074ce36200ac1ae97100`).
