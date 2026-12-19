# First disjoint panel: common genuine lift through row 58

The fixed 56-pivot lift extends to natural rows **0 through 58**, with exact characteristic-zero existence certified by **unit 39152 modulo 65521**. The remaining row of the first four-row panel, row 59, is not in the selected 59-column span: the target-augmented determinant is **61172**. This excludes that span only, not the full genuine image. Rows 60 through 103 were not contracted.

## Extending the same witness

On natural coordinates (56,57,58,59), the unchanged target reads ((0,19739,0,16871)) modulo 65521. The 56-pivot witness reads ((44837,42141,3347,64802)), giving residual ((20684,43119,62174,17590)). The witness was evaluated from the saved raw top and gauge coefficients, using 15 grouped tensor blocks and literal scalar and gauge reads. The exact archived target coefficient expressions were not altered. The ensuing quotient comparison uses all four new coordinates, including the two whose raw target vanishes.

The first measured resource stop was the second raw 22200 gauge response, in exterior descent: the remaining 4,208,747-move allowance was crossed at 4,208,749. The raw copy-0 response was already committed. After restart only the orthogonal copy-1 response was contracted; inverting the copy change and restoring the raw norms reconstructs raw copy 1 from it and the committed copy 0. This changed route took 8,963,203 moves with the original cap, and repeated no committed literal cell. The audit checks that conversion independently.

## Source-independent quotient gains

All 57 candidate IDs were selected without using the target; 54 completed and three did not. These three genuine gauges add the independent directions:

| Gauge | Left and right copy | Quotient on rows 56 through 59 |
|:--|:--|:--|
| Symmetric-traceless 31100, (q_0h) | 0, raw 1 | ((62647,44952,47570,18300)) |
| Symmetric-traceless 31110, (q_0h) | 0, raw 0 | ((21622,51562,30413,65467)) |
| Two-form 31100, (q_0h) | 0, normalized orthogonal 0 | ((62983,25377,29893,23138)) |

The raw norms of the first two right copies are 39173 and 40360. The two-form right copy has norm 6750 and is unchanged by its orthogonal-copy change. On rows 56 through 58, the three-direction determinant times the prior unit 28016 gives 39152. This unit certifies a single exact common preimage on all 59 selected rows. The new residue coefficients ((38835,36215,35606)) leave the complete four-row residual ((0,0,0,42783)). The nonzero entry gives the exact row-59 obstruction for this selected span, since (39152cdot42783=61172mod65521). Residue zeros and residue rank do not establish a characteristic-zero rank ceiling.

The outstanding candidate cap stops are symmetric-traceless 22200 raw gauge ((1,1)) and 22111 raw gauge ((0,4)), both in exterior descent; 22111 ((1,4)) was not restarted after that block stopped. The handoff carries the passing leading three rows, their full corrected square, normalized IDs, and all cached literal values. It resumes at row 59 without a source or top read. The separate panel beginning at 60 was not launched.

The two stages used 228.73 checkpointed seconds and 1,009,942,528 bytes peak RSS. The cache records 626 literal cells, 143,209,641 completed literal moves and 16,480,222 weighted tensor moves. These totals span independent bounded contractions; they do not include unfinished cap attempts. No source, atlas or top replay was used.

[Audit and compatible prefix carry](p05_full32_metric_d9_genuine_first_disjoint_panel-20261203.json) · [Literal and projected ledger](p05_full32_metric_d9_genuine_first_disjoint_panel-20261203-ledger.json) · [Initial checkpoint and logs](p05_full32_metric_d9_genuine_first_disjoint_panel-20261203-input.tgz) · [Arithmetic replay](../../../scripts/offshell11/p05_full32_metric_d9_disjoint_panels_audit.py).
