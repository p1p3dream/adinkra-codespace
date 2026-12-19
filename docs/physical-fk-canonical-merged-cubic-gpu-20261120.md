# Complete merged cubic hook: exact seven-column prefix and GPU optimization

20 November 2026. The canonical projected leading certificate has zero kernel on all 77 columns. The older full-size canonical cubic files retain the distinguished contraction axis and include only the inner route. This separate continuation computes the complete one-contraction Weyl **sketch** for the same bounded canonical target: inner contraction, outer contraction, and the negative cross-bracket identity term. It merges each source pair and added axis into the ordinary commuting momentum triple before hashing. The [literal Weyl formula and controls](physical-fk-cubic-weyl-hook-20261119.md) establish that these operations are necessary. This target still uses the canonical highest slice, not the actual physical quotient.

## Independently authenticated five-column prefix

The complete 109,824 cubic rows at each of the three pinned primes now give **rank 5 of 5 on columns 0 through 4**, using the cubic band alone. Each of the five columns covers its entire literal PBW source. An independent terminal report at every prime agrees on group, column, word count, source transcript, exact raw term count, and PBW plan. The same five literal rows, \([0,64,18304,3,65]\), give nonzero determinant norms \(41966114,\ 843050952,\ 833713916\) at primes \(1073741719,\ 1073741723,\ 1073741783\), respectively. Replacing one of those rows by a duplicate gives zero in each field. The norms were computed in a second implementation as real prime-field determinants, not copied from the Gaussian pivot finder.

[Five complete row arrays, their independent source records and the rank receipt](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/complete-prefix/). Rank five proves independence on those positions only.

## First complete full-size group

Group 5 then published the full merged cubic rows for both columns **5 and 6**. Every one of the 140 words in each lane was processed, admitting **1,447,721,432** raw source terms in total. All three terminal source records matched the literal group, PBW path, exact counts and complete transcript. The full 109,824-row cubic sketch now has contiguous rank **7 of 7** at all three primes. The rank and source bindings were replayed from the archived bytes.

Process wall was **1,382.84 seconds**. CUDA contraction events accounted for **1,326.37 seconds**, about 96% of that process wall. This is a stage-event measurement under the shared device workload, not wall time for a CPU-only baseline or an estimate of device utilization. [Full group 5, terminal checks and local rank replay](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/complete-g5.sha256). Group 6 continued on the same queue.

Group 6 has now published all 109,824 rows for each of columns 7 and 8. Both 140-word lanes matched the independent terminal source, with 822,778,351 and 132,331,028 raw terms. The process took 1,246.92 seconds; cubic events accounted for 1,187.75 seconds. The [full-row local replay](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/complete-g6.sha256) gives **rank 9 of 9** across the contiguous prefix at all three primes. Group 7 began on the same queue.

## Resident execution

The first resident variant reuses immutable device-side source states without uploading expanded coefficient arrays. It matched all 329,472 Gaussian coefficients and the exact source transcript in the complete six-word, 48,048-term group zero. It was nevertheless slower than the expanded path: 8.007 vs. 1.842 seconds in contraction events, 21.71 vs. 15.46 seconds from process start to published rows. It is not the proposed production optimization.

The block variant uses one CUDA block for each source key, gauge channel and source momentum pair. It reuses the exact expanded replacement schedule and compacts signed Gaussian contributions in shared memory before any prime reduction. On opening the checked integer plan, the sum of absolute entries in each schedule must fit a signed 32-bit bin. Native 64-bit stripes hold the prime residues. There are at most three distinct source pairs for any fixed cubic triple, and duplicate pairs are rejected, so at most three reduced residues per source, row and prime enter the stripe bound. Zero-copy here refers to the source payload; the CPU still orchestrates and authenticates output.

| Complete group 0, new paired build | Expanded GPU | Resident block GPU |
|---|---:|---:|
| Contraction CUDA events | 1,483.48 ms | 27.97 ms |
| Group wall after shared plan setup | 3.32 s | 1.90 s |
| Full process wall | 15.04 s | 13.49 s |

The block variant exactly reproduced all row bytes, including 58,752 nonzero cells, and the archived independent source transcript at all three primes. The independent verifier rejected a wrong dispatch flag, a substituted transcript and a changed row with a recomputed self-digest. These are shared-device pilot timings, not a full-run timing or a CPU comparison.

The three-column group-8 check then replayed the same whole word for columns **11, 12 and 13**, with **8,670,210** raw source terms. The block path reproduced all **988,416** Gaussian cells and all three authenticated source transcripts. Contraction fell from **193.64 to 7.98 seconds** and full process wall from **220.50 to 34.20 seconds** (6.45 times faster). This comparison used the same compiled executable with the two original workers sharing the device. It tests a real three-column word and the width-three memory allocation, not all 140 words of that group.

[Replay, binary receipts and mutation controls](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/). After both parity gates passed, the private full groups 5 through 9 queue started group 5. Both existing axis-retaining workers are unchanged.

The next private queue covers the eight repaired B5 paths, groups 10 through 17. It will start only after the earlier queue publishes and certifies the contiguous 15-column prefix. Its references were matched to both the existing canonical source publications and the independent actual-hook source audit. The new shard verifier compares the reciprocal map and complete source transcript against those references, checks the merged row hashes and residues, and rejects legacy B5 paths. This is a queued continuation, not a claim of covered B5 cubic rows.

## Full coverage after the repaired B5 prefix

A separate controller is now live, waiting on the specific full B5 worker before starting groups 18 through 43. This is a serial continuation of the full merged slot, not an additional concurrent GPU worker. Its preflight independently authenticated the 26 tail source records and reproduced the existing all-row matrix digests and rank seven at all three primes. The [full-row verifier](../scripts/fk/seal_canonical_full_merged_cubic.py) requires complete word ranges and all 109,824 rows. It rejects a selected payload even if its selection labels are stripped because the pruned transcript still differs from the authenticated whole source. It also rejects modified row bytes, a substituted source transcript, and a changed legacy report. The final rank can use a full-size minor in the six-monomial slice; where that slice is deficient, the verifier ranks and checks the kernel over all rows. No group in the new tail has been claimed complete. [Preflight, controls, and live queue identity](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-preflight/).

The original full group 7 stopped at the lowering-workspace cap, with 3,140,711,047 resident bytes and a needed 106,470,496-byte allocation against a 3,221,225,472-byte lowering cap. No full row file was published for it, so the dependent controllers correctly stopped. A [new private recovery queue](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/) authenticated the preserved rank-nine prefix and every remaining source reference. It tracks total CUDA budget separately from lowering budget, retries only authenticated cap failures with reserved headroom, and avoids admitting a group already running in the projected slot. It started full group 9 while projected group 7 was active, with full group 7 still pending at a larger initial budget. No certified rows were lost or rewritten.

Full group 9 then published column **14**, covering all 140 words and **847,187,061** raw terms. The authenticated groups 0 through 6 plus group 9 now have **rank 10 of 10 at all three primes**. The source, every row and the three nonzero minors were replayed locally. The new full group also reproduces all **6,912** Gaussian cells in its earlier six-monomial projection. [Full group 9 publication and parity](../results/fk_eq40_20261031/physical-p3-canonical-resident-cubic-20261120/full-tail-recovery/g09/SHA256SUMS). Full group 7 has started at the larger budget; this remains noncontiguous coverage.

This continuation neither replaces the separate [77-column leading kernel proof](physical-fk-canonical-77-projected-leading-exact-20261120.md) nor turns the canonical sketch into physical \(F\) or \(K\).

The [six-monomial projection](physical-fk-canonical-merged-cubic-projection-20261120.md) independently checks selected merged cubic rows and prunes only reciprocal words outside all their pair/axis routes. It does not change the full merged queue.
