# Common genuine lift on the first 56 coordinates

The selected genuine image is surjective on natural chart rows **0 through 55**. Keeping all 53 old pivots, the three quotient directions have unit **35002 modulo 65521**, giving the full **56-row unit 28016**. Thus these 56 equations admit a common characteristic-zero lift. No membership or exclusion has been determined on rows 56 through 103.

## The three new columns

Use the three-coordinate Schur quotient in order ((52,53,55)) from the [completed subtraction](p05_full32_metric_d9_schur_56_block-20261203.md). Its unchanged target is ((19088,61513,14210)) modulo 65521. Every selected column below is from the genuine symmetric-traceless sector.

| Column | Normalized copies | Quotient reads |
|:--|:--|:--|
| Direct 22111 | Left 0, orthogonal right 4 | ((0,0,50302)) |
| (q_0h) 22200 | Left 0, raw right 1 | ((30918,3106,54765)) |
| (q_0h) 31100 | Left 0, raw right 0 | ((58117,33353,47080)) |

For the direct column, the archived top square gives one active correction at this prime: scalar 22111 flattened copy 1 with coefficient 24720. Its literal off-block values are imported from the sealed direct cache, and are subtracted on all 14 quotient rows before applying the 53-pivot projector. The exact correction is defined using the exact old top inverse, not by declaring the other top coefficients zero in characteristic zero. For the new gauges the raw divided norms are 40553 and 41976; the 22200 raw right copy is recovered with orthogonal-to-raw row ((32761,1)). Both gauges have exactly zero top by (q_0^2=0).

The independent replay checks the full projected vectors against the literal reads and recovers coefficient residues ((43284,13801,28443)). A unit minor proves existence of the exact common preimage without interpreting these residues as rational coefficients: use the 56 literal normalized columns and multiply by (M_{56}^{-1}y_{56}) over (mathbb Q(i)). Equivalently use the exact Schur eliminations in the same pivot order. The appended row order ((54,52,53,55)) differs from the natural order by two transpositions, so the combined unit has the same sign in both orders.

## Durable continuation

The six cached unadmitted gauges all project to zero modulo 65521. The bounded continuation completed 36 candidate reads including those six; two additional gauge families, 22211 and 22210, reached the unchanged exterior-work cap and were not retried. Across the completed checkpoints the counted fresh moves are 35,254,996, excluding the unfinished cap attempts. Checkpointed time across the stages was 69.74 s and peak RSS was 406,585,344 bytes. No source, atlas or top computation was replayed.

The ledger retains the 14 literal quotient values for each successful candidate, 29 cached raw direct columns, highest-copy maps and costs, and the 56 raw pivot IDs. The audit also supplies the combined residue coefficients in the raw pivot basis for extending the lift to rows 56 through 103. The [exact target ledger](p05_full32_metric_d9_genuine_53_chart-20261203-target.json) remains unchanged.

[Arithmetic audit](p05_full32_metric_d9_genuine_56_unit-20261203.json) · [Literal and normalization ledger](p05_full32_metric_d9_genuine_56_unit-20261203-ledger.json) · [Imported checkpoints](p05_full32_metric_d9_genuine_56_unit-20261203-input.tgz) · [Replay driver](../../../scripts/offshell11/p05_full32_metric_d9_quotient_56_audit.py).
