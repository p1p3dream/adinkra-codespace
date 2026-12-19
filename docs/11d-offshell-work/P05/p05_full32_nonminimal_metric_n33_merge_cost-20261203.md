# N[3,3]: Read-only merge of the committed A1 prefix

The direct A1 manifest covers B indices `[0,4144229)`. A read-only 28-way merge verified the hash and record count of each committed run, summed equal keys modulo 65521, and dropped zero sums. It read 351,934,224 records, cancelled 27,192,650 distinct keys, and left **166,465,028** distinct nonzero keys. No merged file was written. A five-run control compared exact modular cancellation and multiplicity counts with an independent in-memory accumulator.

With (b) bad lambda/spectator slots and (r) active theta slots, the two distances are (d_o=b+|r-6|) and (d_f=4-b+|r-2|). Their sum is at least 8. Thus the common A1 support has (d_o=d_f=4), equivalently (b=r-2) and (2\le r\le6). The next-power output cuts (d_o\le2) and (d_f\le2) are disjoint. Every accepted slot pair emits nine literal words; the cost counts words before output collisions or signs cancel.

| Prefix support after merge | Surviving keys | Ordinary A2 pair words | Flipped A2 pair words |
|---|---:|---:|---:|
| Common | 108,879,736 | 13,474,978,425 | 14,156,020,458 |
| Ordinary only | 57,585,292 | 19,324,112,967 | 0 |
| Total | 166,465,028 | 32,799,091,392 | 14,156,020,458 |

Deduplication lowers the ordinary A2 prefix cost from 70,431,746,445 to 32,799,091,392 words, still at least 14 tiles at the 2.5-billion cap if contracted as its own additive contribution. The flipped common contribution alone would take at least six such tiles if kept separate. These are costs for the saved prefix as a separate contribution, not lower bounds after combining it with the unsaved outputs, which can cancel.

## Exact reuse and remaining blocker

Write (B=P_3(C_B)u) and (P_3(C_A)=c_0+C_A Q(C_A)), where (Q=c_1+c_2 C_A+c_3 C_A^2). Leave the degree-zero term separate. Each A1 output tile then enters linearly as (Q(C_A)) of that tile. Apply the ordinary terminal functional, or use the reversed functional with the **whole** (P_3) identity on the compact-fixed channel. This moves the reversal to the readout, rather than assigning reversal to individual Casimir powers.

The committed common A1 part is the same projection of (C_A B_{m prefix}) for either route. To complete the flipped input, retain that part and generate only flipped-only outputs on the committed B prefix, plus all flipped outputs on the tail. The full flipped A1 count is 2,267,781,291 words on 5,536,893 eligible B records. Reusing the common part saves 1,197,459,576 words; the remaining A1 count is **1,070,321,715**. This does not certify disk use or later powers.

The preserved direct work directory occupies 6,425,674,882 bytes, including the failed transaction files. Only 16,776,062 bytes remain under the 6 GiB guard, 1,154 bytes less than the existing reserve. Materializing the merged prefix alone would take 1,997,580,336 bytes. A virtual merge avoids that write, but does not make the literal A2 pass fit. A transpose of the readout is algebraically exact but needs a factored evaluation of (Q(C_A)^*F) on the merged support to avoid this explicit pair-word cost. No such evaluator or bounded downstream route is certified here. No checkpoint was deleted or modified, and no angular/cofactor run was launched.

[Receipt](p05_full32_nonminimal_metric_n33_merge_cost-20261203.json) and [read-only verifier](../../../scripts/offshell11/p05_full32_nonminimal_metric_n33_merge_cost.py).
