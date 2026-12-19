# Completed Schur residual on the first 56 chart coordinates

On natural coordinates 0 through 55, the target is **not in the characteristic-zero span of the selected 53 genuine pivots**. After subtracting the top lift, the ten old gauges and the 53rd pivot, the four new coordinates (52,53,54,55) read
[
(19088, 61513, 0, 14210)pmod{65521}.
]
Appending the target column and row 52, 53 or 55 to the selected 53-square gives unit 29722, 60763 or 38644, respectively. These are exact nonmembership certificates for that selected span. They neither upper-bound the full genuine image nor decide membership on the 104-coordinate chart.

## Completing the weighted direct read

The 41000 resolver returns the identity one-copy change and the archived highest norm 62146. Its bound archive records reads 33147 and 26787 on top rows 7 and 14. Neither top row was re-evaluated. We imported the seven completed direct columns and resumed at 41000, the first missing ID.

The 34 modularly active missing IDs belong to 15 compatible highest-weight blocks. In each block the left/right coefficient matrix (U) is factored as (AB) and reconstructed entry by entry modulo 65521. For each of its 17 rank factors across the blocks, combine left highest vectors with the relevant column of (A), and combine right highest vectors with the matching row of (B) divided by their individual projection norms. The projection of this combined right vector is linear: it is not divided by its own norm. The ledger retains each original ID, the highest-copy normalization, (A,B), and the 14 output values per factor. Top coefficient index 40 is zero modulo the prime only; its exact coefficient expression has not been set to zero.

For an independent sum check, coordinate 42 of the combined scalar 22111 left highest reads 36458. The two separately sealed literal values 52340 and 26234, with coefficients 21623 and 40699, give the same value at the prime. The weighted direct continuation took 16,480,222 contraction moves in total, with at most 3,186,185 in a highest-weight block.

## Binding the old gauge basis and subtracting it

The two missing 22100 gauge responses share one exterior descent. Folding identical covectors within each row reduces 7,138 packets to 4,295 and gives a combined cost of 7,109,345 moves. The shared calculation uses orthogonalized right vectors. The historical Schur pivots use the **raw**, individually norm-divided right copies. If (r_{perp,1}=r_{mathrm{raw},1}+54601,r_{mathrm{raw},0}), the conversion first restores the orthogonal norms ((52021,61215)), inverts the copy change, and divides by the raw norms ((52021,60840)). The initial determinant comparison failed before this conversion. The checkpoint was recovered algebraically with no literal replay.

After conversion, the earlier (2	imes2) Schur block (left(egin{smallmatrix}31202&52980\24960&39883end{smallmatrix}ight)), the next read ((10797,21773)), and the Weyl read 42653 all reproduce their archived values. The old combined unit returns to 50998.

Only after assembling (Q_o u) did we solve for the old gauge coefficients. The four new reads after the first 52 pivots are ((19088,61513,45485,14210)). The reduced 53rd pivot reads ((0,0,48417,0)), so its coefficient is 21438. The final residual agrees with a single simultaneous 11-gauge solve. The augmented units are the sealed 53-square unit 11281 times the corresponding residual, with no use of residue rank as a characteristic-zero upper bound.

The 14 quotient reads and the arithmetic checkpoint took 29.86 s and 532,299,776 bytes peak RSS under the unchanged caps. The sealed exact 104-target ledger, including all factored top expressions, is unchanged. No source, atlas or top replay was used.

[Audit and augmented units](p05_full32_metric_d9_schur_56_block-20261203.json) · [Weighted Schur ledger](p05_full32_metric_d9_schur_56_block-20261203-ledger.json) · [Checkpoint and imported inputs](p05_full32_metric_d9_schur_56_block-20261203-input.tgz) · [Arithmetic audit](../../../scripts/offshell11/p05_full32_metric_d9_schur_continuation_audit.py).
