# A complete 104-coordinate compact joint chart

**Result.** The fixed-pair unrestricted compact joint readout has a complete evaluation chart with unit **47371 mod 65521**. The chart preserves the 42 original top rows and the ten sealed genuine quotient pivots in their original order, then adds 52 quotient coordinates. This is a chart for the compact readout, not genuine Lorentz-filtered surjectivity.

## Source-independent construction

Start with the exact 104 width of the [compact pair normal form](p05_full32_metric_d9_compact_normal_form-20261203.md). The candidate panel contains 172 rows: 52 immutable rows from the [genuine 52-row certificate](p05_full32_metric_d9_genuine_final_schur-20261203.md) and 120 new signed-orbit representatives. The latter are selected by a deterministic hash order, stratified by whether the radical sextuple contains \(\theta^5\), cycling through radical orbits before taking another representative from any orbit. No target values enter selection or elimination.

The compact highest equations use the four transverse simple roots and the active cubic quadric trace, not the longitudinal raising equation. The left covectors have the six-radical, two-active exterior bidegree, with the literal \(C\)-dual pairing. On top rows the right evaluation includes the stored spectator, including the diagonal spectator \(a\); the exterior covector includes the contraction by \(a\). On quotient rows the two active labels avoid 16 and 18, so they are coefficients in the actual \(m\)-quotient, not a restriction deleting part of the quotient class after evaluation.

Good-prime highest-vector solves, including rank equal to the character bound, bind the normalization of each compact copy. Each left descendant is shared across packet rows and right multiplicity copies. Eight highest blocks give 111 normalized compact columns, stopping when greedy elimination in the fixed row order reaches 104. The nonzero square certifies characteristic-zero independence. The proven width is 104, so the chart is complete; the remaining 17 compact columns need not be evaluated. The input archive keeps the immutable row IDs, right and left copy IDs, actual residue columns, and normalized highest vectors.

The job took **40.12 s**, with **201,785,344 bytes** peak RSS and **35,482,488** counted contraction moves across eight blocks. The largest block used **11,609,684** moves, below the existing 15-million cap; the packet stack has 34,336 entries. No genuine top column or source coefficient was replayed.

## Reusing the chart

The [coordinate ledger](p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz) gives the 104 literal evaluation functionals and their compact column minor. It includes the inverse and the reduction of all 172 sampled rows at the good prime; the audit independently multiplies back against every one of the 111 evaluated columns. The functionals themselves are a characteristic-zero basis. The supplied numeric inverse and row-reduction coefficients are residues, not exact rational row identities.

The coordinate slots are:

| Slots | Functionals |
|:--|:--|
| 0 through 41 | Sealed top chart |
| 42 through 51 | Sealed genuine quotient pivots |
| 52 through 103 | New quotient basis directions |

Every allowed genuine \(B_8\) can now be compared in these coordinates, with the same top and ten gauge pivots and a 52-dimensional complementary row budget. No further atlas scan is required. Of the 52 new target slots, 27 are already structurally zero from the factor \(\Theta(e_{20})=\theta^5\); the remaining 25 were not read in this source-independent run. No new genuine-image rank or target lift is claimed here.

[Arithmetic receipt](p05_full32_metric_d9_compact_full_chart-20261203.json) · [Coordinate ledger](p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz) · [Inputs and highest vectors](p05_full32_metric_d9_compact_full_chart-20261203-input.tgz) · [Builder](../../../scripts/offshell11/p05_full32_metric_d9_compact_full_chart.py) · [Audit](../../../scripts/offshell11/p05_full32_metric_d9_compact_full_chart_audit.py).
