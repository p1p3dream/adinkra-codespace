# Fixed-pair metric correction: final projected batch

The [400 selected crosses](p05_full32_metric_d9_genuine_panel100_103_bootstrap-20261203.json) were preserved. The target residual for natural rows 100 through 103 was (32181,21407,27828,35310), modulo 65521. The new projected operator was built from this carry, not from a previous separator.

| Direct Weyl type | Left/right copy | Native norm mod 65521 | New four-vector |
|---|---|---:|---|
| 41111 | 0/1 | 16813 | (0,0,2205,0) |
| 41111 | 0/3 | 41850 | (0,0,33627,0) |
| 41111 | 0/4 | 65296 | (0,0,17614,0) |
| 42200 | 0/1 | 32948 | (33377,14394,61175,17718) |
| 43000 | 0/0 | 52021 | (0,0,56950,0) |
| 42110 | 0/1 | 10474 | (0,0,16247,0) |

All selected sibling controls returned zero after projection, with their two nonzero raw projection contributions checked against the frozen cache. Every completed axis passed a separate signed literal branch comparison. The 41111 and 42200 gains give ranks 1/2 then **2/3** for the projected and target-augmented matrices; the later bound siblings add no rank. On these six columns the separator (1,157,0,0) vanishes and reads **51509** on the target. The natural first three rows of the two gains and target have determinant **54303**.

Pricing was repeated on that separator. Frames 42210 and 43110 obtained native highest bindings, but the very first projected axis exceeded the unchanged work cap, respectively at the Gram-factor step (15000048 moves) and the projection-pivot step (15000061). No projected coefficient was read for either type. The old 42111 cap remained parked and was not retried. The largest completed axis cost 5795347 moves. The scope is exactly six tested columns modulo 65521. There is no complete 104-row substitution, no characteristic-zero exclusion of the full generator family, and no carrier claim.

[Projected receipt and bound frames](p05_full32_metric_d9_genuine_panel100_103_weyl_roster-20261203.json) · [Independent arithmetic and native binding audit](p05_full32_metric_d9_genuine_panel100_103_weyl_roster_audit-20261203.json).
