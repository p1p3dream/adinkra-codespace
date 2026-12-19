# Held-out test of column 15

**Complete.** The measured held-out determinant is 63827; the [full fifteen-row determinant](minor.json) is **41493 modulo 65521**. The [independent calculation](independent-minor.json) agrees. The original plan below identifies the signs and data dependencies.

Arithmetic is modulo 65521. The retained 13-row system fixes the adjustments before either held-out outcome can affect them. Write h for the adjusted fourteenth column and g for the adjusted fifteenth column. The held-out tuple s is (1,120,30,32703); t is (1,180,30,49023).

The intended full determinant, in row order R,s,t and column order A,h,g, is **61590 × (841 g(t) − h(t) g(s))**. The 841 is the previously audited h(s). No new h(s) read is required. The two-witness determinant 98304 certifies test-row admissibility only and does not enter this calculation.

The raw charge sources at t, the two new column-15 bank controls, and the normalized source-only C35-2 fold at t are bound by the JSON receipts in this directory. The latter contains 915844 signed requests, is already scaled by 64936, and has zero native visits. A normalized stencil is not a scalar. An independent audit of physical terms and of the full signed combination is required for promotion.

### Rechecking the signed source

The [portable source stencils](evidence/source-stencils.tar.gz) contain the signed chart shards and old normalized stencils used in the held-out combination. Extract to a fresh directory X. Build `held_independent` from [the verification crate](../prefix-proof-tools/) and run:

```text
held_independent BASE/held-out-test X X X/sealed/lower-stencil.json X/fold/raw-h-t.json
```

The result must match [the three source digests](independent-source-merges.json). Supplying the audited h(t) as the final argument additionally produces the combined determinant stencil hash. This checks coefficients and signs without reading the physical seed or rerunning the old pivot.

### Completed test

The [h(t) admission](ht/admitted.json) yields 8632. The [final signed observation](D/admitted.json) yields 63827. The 95 new terms for D are disjoint from the 3828 new terms for h(t). The [independent join](schur-verified.json) and [full minor](minor.json) certify **41493 modulo 65521**. For the complete interpretation and its characteristic-zero premises, see the [result note](../../p05_117_fifteenth_pole_minor_20261209.md).

For this test the [Lean file](PoleMinor.lean) was checked with Lean 4.19.0 and no external packages. It verifies the numeric prefix product, h(t), Schur value and nonzero determinant, not the gauge or representation hypotheses.
