# All 77 canonical cubic columns verified on the full row layout

**30 November closeout:** Group 30, the final group, finished at the higher cap. The existing controller exited successfully at **4:24 PM MST** with **44 of 44 groups** and **77 of 77 columns**, each with 109,824 rows at all three primes. This is the complete canonical **merged cubic sketch**, not a claim that the unsummarized underlying operator has been archived or that the physical source-to-target gauge problem is solved.

The [local full-row rank receipt](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/final-77-20261130/full-rank.json) is byte-identical to the controller's publication. It authenticates **25,369,344 Gaussian cells**. The [overlap replay](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/final-77-20261130/all-77-overlap-and-rank-replay.json) separately regenerated the earlier projection from source operands and compared every retained cell across the full archive: **532,224** match, of which **470,016** compare distinct reports. SHA-256 of the final rank receipt: `b8103d7773d5ea63e33e492185ae484680b46c65515a32128ebf584ed7352cda`.

The [disjoint-row check](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/final-77-20261130/disjoint-from-six-monomial-rank.json) discards all six previously selected monomials before elimination. Even the remaining 107,520 rows per column have rank **77** at all three primes. The determinant norms in the order listed below are 657,807,848, 1,060,237,018, and 536,422,342. This supplies a second proof of the zero canonical kernel, without any selected row reused.

Group 30 added ordinals 48, 49 and 50. Its first attempt hit the same internal cap after 28 minutes 44 seconds; the retry took 85.05 minutes, including 81.33 minutes in cubic CUDA kernels. The recovered controller log accounts for **194.5 minutes** of cap-failed attempts during this run. Carrying successful workspace caps forward and checkpointing partial group work would address those losses. The tested modular-folding shortcut was not deployed in this run.

## Original independent projection

29 November 2026. The completed merged cubic projection was recovered from Stonkbot and replayed locally from the row payloads and independent source bindings. It covers **all 44 groups and all 77 columns**. The Gaussian determinant norms of the 77-column minors are:

| Prime | Rank | Nonzero determinant norm |
|---:|---:|---:|
| 1,073,741,719 | 77 | 691,153,142 |
| 1,073,741,723 | 77 | 547,278,534 |
| 1,073,741,783 | 77 | 341,394,904 |

This is the canonical merged sketch on monomial ordinals 0, 1, 10, 20, 75, 120. The local receipt is byte-identical to the remote publication. The nonzero minors prove the characteristic-zero right kernel of this cubic sketch is zero. Because restriction to the six monomials is a linear projection of the full canonical cubic map, its injectivity also excludes a right-kernel vector of the full canonical map on the same 77 columns. This does not assert that every unselected entry has been computed. The [complete recovered replay](../results/fk_eq40_20261031/physical-p3-canonical-merged-projection-20261120/recovered-77/) includes the row payloads, reciprocal ledgers, source receipts and determinant witnesses.

The separately recovered axis-retaining publication also covers all 77 columns, through group 43, with no missing corrected B5 replacements. Its published leading, inner cubic, and joined diagnostic ranks are 77 at all three primes. It retains the inner route only; this report is archived as a cross-check, not presented as a fresh local replay of those full operands.

## Full-row recovery

After the 21 November reboot, the Stonkbot device names had swapped relative to the persistent fstab entry. The specific training volume's UUID and the root UUID were checked before restoring the training volume at its existing mount point. No fstab entry or root filesystem content was modified. The old data and finished receipts were intact. Another reboot can still lose the mount until the persistent entry is corrected.

The full 109,824-row-per-column worker had retained groups 7 through 9 and had rejected group 10, which was dispatched in the default source chart. The first repaired run explicitly selected the corrected B5 chart for groups 10 through 17 and certified all eight replacements. All groups 0 through 17 now replay locally, with **rank 23 of 23** at each prime. The later tranches use inputs relative to the original canonical worktree; the resumed worker runs from that worktree while publishing to a new private output directory. This retained all certified shards and avoided rerunning them. Full group 32 then added columns 53 and 54. The [local full-row join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g32-20261129/full-0-through-17-plus-32-local.json) has rank 25 of 25 at all three primes. Group 36 then added column 69. The [new local full-row join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g36-20261129/full-0-through-17-plus-32-36-local.json) has rank 26 of 26; its coverage after group 17 is not contiguous. Group 35 then added columns 60 and 61. Its 1,286,350,219-term full traversal finished in 519 seconds. The [new local full-row join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g35-20261129/full-0-through-17-plus-32-35-36-local.json) has rank 28 of 28 at all three primes. Group 33 then added columns 55 and 56. The [latest local full-row join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g33-20261129/full-0-through-17-plus-32-33-35-36-local.json) has rank 30 of 30 at all three primes. Group 38 then added column 65. The [latest local full-row join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g38-20261129/full-0-through-17-plus-32-33-35-36-38-local.json) has rank 31 of 31 at all three primes. Group 34 continued on Stonkbot. [Full-row prefix and restart receipts](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-through-g17-20261129/).

Neither canonical certificate substitutes for the corrected literal physical test. The [frozen six-item audit](physical-fk-six-item-audit-20261119.md) distinguishes the fixed 77-column physical obstruction from the independent matter gauge arrows missing in the unchanged source. The cubic recovery does not supply those arrows.

### 30 November checkpoint: 46 full-row columns

Nine newly recovered groups (19, 22, 25, 29, 34, 37, 40, 41, and 42) add 15 columns. The [full local join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-through-g42-20261130/full-32-groups-46-columns-local.json) authenticates **32 of 44 groups and 46 of 77 columns** at all 109,824 rows per column. The Gaussian determinant norms of the 46-column minors are 727,789,558, 38,917,997, and 952,086,043 in the prime order above. The [operand list](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-through-g42-20261130/full-32-groups-46-columns-operands.json) reproduces the join byte for byte. On the new columns, all [103,680 selected Gaussian cells](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-through-g42-20261130/new-full-groups-projected-row-crosscheck.json) agree with the independently sealed six-monomial archive, including corrected source bindings. The full-row rank receipt has SHA-256 `e3b14b465831054ec1f6d3fa58c506003f99a7791aa6cf7511fec0d17154eed6`.

The [all-column overlap audit](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-through-g42-20261130/full-32-group-overlap-and-all-77-projected-replay.json) joins both checks in one replay. All 44 projected groups replay from their row payloads, source bindings and reciprocal ledgers; all 46 available full-row columns agree on the six retained monomials, across **317,952 Gaussian cells**. Of these, 255,744 are comparisons between distinct reports; the prefix shares the same reports. The checker rejected a nonzero coefficient change with a freshly recomputed payload hash, so the overlap check does not rely only on checksums. Both local executions produced the same receipt. The [replay tool](../scripts/fk/audit_canonical_full_projection_overlap.py) accepts additional sealed full-row shards without changing the all-77 projected rank test.

Full rows were still outstanding for groups 18, 20, 21, 23, 24, 26, 27, 28, 30, 31, 39, and 43 at this checkpoint. The existing controller was verified live while processing group 18. The 77-column zero-kernel decision remains exact by projection; the outstanding work is the complete full-row archive, not a search for another canonical survivor. The corrected literal frozen joint kernel and the missing independent three-form and gravitino gauges remain separate physical statements.

### Group 27 sealed: 74 full-row columns

Group 27 added ordinals 41, 42, 43. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g27-20261130/full-rank.json) authenticates **74 of 77 full-row columns in 43 of 44 groups**, with rank 74 at all three primes. Its new rows matched all **20,736** selected Gaussian cells of the sealed projection. The first attempt hit the internal workspace cap after 29 minutes 58 seconds. The automatic retry at a 4.75 GiB outer cap finished in 84.42 minutes, including 80.77 in cubic CUDA kernels. The controller then started the final group, group 30.

### Group 23 sealed: 71 full-row columns

Group 23 added ordinals 32, 33, 34. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g23-20261130/full-rank.json) authenticates **71 of 77 full-row columns in 42 of 44 groups**, with rank 71 at all three primes. Its new rows matched all **20,736** selected Gaussian cells of the sealed projection. The first attempt finished in 83.00 minutes, including 79.41 in cubic CUDA kernels. The controller then started group 27. Only groups 27 and 30 remain.

### Group 24 sealed: 68 full-row columns

Group 24 added ordinals 35, 36, 37. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g24-20261130/full-rank.json) authenticates **68 of 77 full-row columns in 41 of 44 groups**, with rank 68 at all three primes. Its new rows matched all **20,736** selected Gaussian cells of the sealed projection. The first attempt hit the internal workspace cap after 55 minutes 22 seconds. The automatic retry at a 4.75 GiB outer cap finished in 82.65 minutes, including 79.10 in cubic CUDA kernels. The controller then started group 23. Groups 23, 27 and 30 remain.

### Group 28 sealed: 65 full-row columns

Group 28 added ordinals 44, 45, 46. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g28-20261130/full-rank.json) authenticates **65 of 77 full-row columns in 40 of 44 groups**, with rank 65 at all three primes. Its new rows matched all **20,736** selected Gaussian cells of the sealed projection. The first attempt hit the internal workspace cap after 42 minutes 47 seconds. The automatic retry at a 4.75 GiB outer cap finished in 71.52 minutes, including 68.38 in cubic CUDA kernels. The controller then started group 24. Groups 23, 24, 27 and 30 remain.

### Group 31 sealed: 62 full-row columns

Group 31 added ordinals 51, 52. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g31-20261130/full-rank.json) authenticates **62 of 77 full-row columns in 39 of 44 groups**, with rank 62 at all three primes. Its new rows matched all **13,824** selected Gaussian cells of the sealed projection. The first attempt hit the internal workspace cap after 27 minutes 56 seconds. The automatic retry at a 4.75 GiB outer cap finished in 55.09 minutes, including 52.63 in cubic CUDA kernels. No previously sealed group was invalidated. The controller then started group 28; five groups remain.

### Group 26 sealed: 60 full-row columns

Group 26 added ordinals 39, 40. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g26-20261130/full-rank.json) authenticates **60 of 77 full-row columns in 38 of 44 groups**, with rank 60 at all three primes. Its new rows match all **13,824** selected Gaussian cells of the sealed projection. The worker took 50.75 minutes, including 48.54 in cubic CUDA kernels. The controller then started group 31; six groups remain.

### Group 21 sealed: 58 full-row columns

Group 21 added ordinals 29, 30. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g21-20261130/full-rank.json) authenticates **58 of 77 full-row columns in 37 of 44 groups**, with rank 58 at all three primes. The new rows match all **13,824** selected Gaussian cells of the sealed projection. The worker took 50.37 minutes, including 48.20 in cubic CUDA kernels. The controller then started group 26; seven groups remain.

### Group 20 sealed: 56 full-row columns

Group 20 added ordinals 27, 28. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g20-20261130/full-rank.json) authenticates **56 of 77 full-row columns in 36 of 44 groups**, with rank 56 at all three primes. The new rows match all **13,824** selected Gaussian cells of the sealed projection. The worker took 50.03 minutes, including 47.90 in cubic CUDA kernels. The controller then started group 21; eight groups remain.

### Group 39 sealed: 54 full-row columns

Group 39 added ordinals 66, 67, 68. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g39-20261130/full-rank.json) authenticates **54 of 77 full-row columns in 35 of 44 groups**, with rank 54 at all three primes. The new rows matched all **20,736** selected Gaussian cells of the independent projection. It took 48.14 wall minutes, of which 46.03 were in the cubic CUDA kernels. The controller then started group 20; nine groups remain.

### Group 43 sealed: 51 full-row columns

Group 43 added the three last ordinals, 74, 75, 76. The [read-only join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-after-g43-20261130/full-rank.json) authenticates **51 of 77 full-row columns in 34 of 44 groups**, with rank 51 at all three primes. Its new rows match all **20,736** selected Gaussian cells of the independent projection. The worker reported 46.77 minutes of wall time with 44.67 minutes in cubic CUDA kernels. The controller advanced to group 39, with ten groups left. This does not change the physical no-lift result.

### Group 18 sealed: 48 full-row columns

The existing GPU producer finished group 18, columns 23 and 24, at all three primes. The [read-only local join](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/recovered-plus-g18-20261130/full-rank.json) is now **33 of 44 groups and 48 of 77 columns**. In the prime order above its minor norms are 63,899,538, 951,217,455, and 208,697,373; SHA-256 `0304a3af4588a6b56725b3f2ef9bed208fa2cc12df752870928dbdac7edaad5b`. Group 18 matches all **13,824** retained Gaussian cells of the independent projection. Its worker reported 36.44 minutes of wall time, including 34.86 minutes in cubic CUDA kernels. The controller continued directly to group 43, with 11 groups still to seal. This enlarges the canonical archive, not the physical gauge image.

### Read-only checkpoint collection

The [collector](../scripts/fk/collect_canonical_full_checkpoint.py) reads only the producer's sealed publications. It checks shared local/remote receipts, downloads only new groups, authenticates the full payload and source binding, checks agreement with the selected archive, and seals the exact joined rank. It does not signal the worker or write into the producer's run. An unpublished or corrupt shard is not counted.

An archived 23-group starting point recovered all nine subsequent groups and reproduced the 46-column receipt byte for byte. A second pass with no new groups wrote nothing. A flipped row byte caused the collector to reject the shard without publishing a checkpoint. The actual Stonkbot census at this checkpoint also returned no new sealed groups.

## Next exact cubic acceleration

The opt-in resident shadow replaces division by each of the three pinned primes with two exact folds around $2^{30}$. The 811,032 signed, unsigned and modular-product boundary cases agree with an independent integer remainder oracle. The same-binary baseline/fold/fold/baseline shadow uses the complete first word of group 8, all three source columns and 988,416 Gaussian cells. Every run matches the independent archived row bytes and source transcripts. Mean CUDA kernel time is **6.85 s versus 4.88 s**; mean worker wall is **31.56 s versus 29.56 s** on the shared 4090. This is approximately 29% less kernel time and 6% less wall time on that word, not a queue-wide forecast. The later group 36 replay covers words 111 through 113 and 8,361,596 source terms, with another four byte-identical outputs. It reduces mean kernel time from **6.44 s to 5.88 s** and wall from **19.96 s to 19.24 s**. Production remains unchanged. [Both exact paired timing controls](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/fast-prime-shadow-20261129/paired-g08-and-g36-exact.json).
