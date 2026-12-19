# Canonical producer replay with fused quadratic CUDA rows

20 November 2026. The [verified compact kernel](physical-fk-p2-compact-shared-20261120.md) is now wired into the actual three-prime producer behind ADYNKRA_P3_COMPACT_LEADING=1. The default is unchanged. The producer authenticates the common integer leading plan in all three fields and restores the checkpoint's leading rows directly into the shared device accumulator. The existing union traversal and cubic contraction still run as before. For host-packed input, the leading stage consumes the same prime-and-lane residue buffer already produced for the cubic stage, without a second host modulo pass. Its GPU stream is separate and still performs its own upload. For device-packed cubic input, the leading stage currently needs a host fallback for packing.

The producer retains no per-prime quadratic device contexts during compact execution. It still builds the original runtime identities during preflight. Compact buffer bytes are explicitly included in the contraction-memory accounting. On the first three-column pair, the leading-side buffers fell from **237,133,644** to **137,877,736 bytes**. This is an allocation measurement, not total GPU usage. The checkpoints, raw source hash updates, contribution counts, column ordering and published row encodings are unchanged. The new leading stream rejects truncated, noncanonical and duplicate restore attempts.

The [restore test](../cuda/fk_quadratic_compact_shared_canary.cu) starts from deliberately nonzero coefficients close to the field limits and matches the dense calculation plus the independently computed seed in all **456,192** Gaussian cells. It verifies intermediate folds and repeated reads; memcheck and synccheck reported zero errors. The raw sanitizer logs and all producer comparison receipts are [archived together](../results/fk_eq40_20261031/physical-p2-compact-integrated-20261120/).

The first matched group-27 pair used the same executable, the same authenticated checkpoint at word 134, and the same native cubic path. It advanced **68 batches and 26,590,446 raw terms** to word 136. All nine cubic files, all **228,096** embedded leading coefficients, running source hashes and counts, and the durable cursor sequence match both across the two modes and against the independent native resume reference. Runtime timestamps, CUDA timings and allocation telemetry are not algebraic fields and need not match.

| First group-27 pair, seconds | Three separate quadratic contractions | Compact shared quadratic contraction |
|---|---:|---:|
| Quadratic CUDA contraction events | 8.045 | 1.839 |
| Two words, computation plus checkpoints | 31.085 | 23.660 |
| Complete resumed worker, including setup | 55.157 | 46.968 |

The first pair saves **14.8%** in complete wall time and **23.9%** in computation plus checkpointing. Across the full baseline/compact/compact/baseline sequence, the means are **55.167 vs 48.877 seconds** for the worker (**11.4% lower**), **31.276 vs 24.816 seconds** for computation plus checkpoints (**20.7% lower**), and **8.084 vs 1.879 seconds** for quadratic CUDA contraction (**76.8% lower**). All four legs match the same independent checkpoint reference. The 4090 was shared with both live groups, so this is a measurement for the checkpoint slice, not a forecast. [Balanced parity and timings](../results/fk_eq40_20261031/physical-p2-compact-integrated-20261120/group27/balanced.json).

An independent observer also copied the intermediate **word 135, batch 6,268** commit from the live owners of each private run, before either producer removed its superseded files. It authenticated the actual executable and all three locks, then verified all nine cubic files and every algebraic field, including the embedded leading rows and source state, at that first commit. This covers both durable commits in the two-word test, not only the endpoint. [Intermediate parity](../results/fk_eq40_20261031/physical-p2-compact-integrated-20261120/intermediate-parity.json).

The reversed-order group-23 pair starts at word 431 and advances **56 batches and 21,833,713 terms** to word 433. The same independent artifact and state comparison passes. The full worker falls from **50.195 to 46.719 seconds** (**6.9%**); computation and checkpointing fall from **24.339 to 22.032 seconds** (**9.5%**). CUDA quadratic contraction falls from **6.056 to 1.679 seconds** (**72.3%**). This corroborates the direction with a different source slice, not a second balanced four-run measurement. [Group-23 receipt](../results/fk_eq40_20261031/physical-p2-compact-integrated-20261120/group23/second-group.json).

The clean-start group-zero producer also finished all **six words and six batches**. The independent publication audit matches all three final cubic artifacts byte for byte, all embedded leading row digests and source transcript digests, and both terminal checkpoint transitions against the archived canonical result. This tests actual final publication rather than the intentional early stop used for the matched replays. [Cold-start publication receipt](../results/fk_eq40_20261031/physical-p2-compact-integrated-20261120/cold-parity.json).

Neither live worker was changed. This optimizes the bounded canonical diagnostic, not the missing full ordinary physical gauge arrow.

## Current live-checkpoint compatibility

A fresh, read-only capture authenticated the original group-27 owner at **word 329**, its executable and all three live prime locks. Three isolated workers resumed that exact checkpoint to word 331: the original live binary, the candidate with both switches off, and the candidate with native cubic atomics and the compact leading fold enabled. All three processed **70 batches and 26,878,863 raw terms**. They agree on all nine cubic files, all embedded leading rows, both durable cursors, every source hash and count, and the rest of the algebraic checkpoint.

| Path | Full wall time | Computation plus checkpoints for two words |
|---|---:|---:|
| Original live executable | 86.33 s | Not instrumented |
| Candidate, switches off | 86.82 s | 62.55 s |
| Candidate, both switches on | 51.14 s | 25.58 s |

This is **41.1% less full wall time** and **59.1% less measured two-word work** against the matched candidate baseline on this shared-device sample. It is not a full-group forecast. The [three-leg receipt and durable archive](../results/fk_eq40_20261031/physical-p3-live-g27-cutover-parity-20261120/) verify the entire continuation on current production data. Neither original worker was restarted or signaled.
