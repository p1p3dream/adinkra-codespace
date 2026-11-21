# Canonical cubic GPU performance, November 19

The exact three-prime $p^3D^{11}$ contraction already runs on the RTX 4090. The canonical runner also performs GPU quadratic folds. CPU work remains in source traversal, raw fanout accounting, hashing and checkpointing. Thus a fused-kernel event is not an end-to-end wall clock, and the remainder after subtracting that event is not a CPU measurement.

## Exact two-word replay while the canonical run continued

All three builds resumed group 20 at the same authenticated word-430 checkpoint and processed 38 identical batches to word 432. Both columns, 27 and 28, were active at all three primes. For every build, the six cubic checkpoint artifacts match byte for byte. The 152,064 embedded quadratic Gaussian row entries also match across the JSON checkpoints. Raw and reduced contribution counts and source hash states are identical. The full receipt and replay scripts are in [the benchmark directory](../results/fk_eq40_20261031/physical-p3-gpu-signed-bins-canary-20261119/).

| Fused GPU path | CUDA event time | Worker wall, including setup | Between first and second word commits |
|---|---:|---:|---:|
| Unchanged 64-bit shared bins | 11.926 s | 38.942 s | 8.337 s |
| 32-bit shared bins with pre-scaled inputs | 18.924 s | 45.892 s | 11.483 s |
| 64-bit shared bins with pre-scaled inputs | 11.516 s | 39.715 s | 8.907 s |

The actual maximum $L^1$ sum of signed coefficients for any schedule was 1,564,156, so compact shared bins are exact even under arbitrary atomic addition order. Static shared memory fell from 14,480 to 8,848 bytes per block, but the compact version took longer in this replay. The reworked 64-bit path improved the measured contraction event by 3.4%, not the wall clock. These are overlapping runs on a busy device, not an isolated throughput comparison. Neither variant replaced the production binary.

## Live utilization, not peak throughput

A roughly 30-second passive sample of the original worker showed device activity between 73% and 99% and process consumption of 32 CPU core-seconds. The three committed words bracketing that sample took 39.382 seconds, with 26.723 seconds in fused cubic CUDA events (68%). The remainder includes the GPU quadratic folds, transfers, source enumeration and checkpointing. This is not a CPU-versus-GPU speedup or a profiler occupancy measurement.

## Native atomics, two exact replays

The original cubic output path uses a modular compare-and-swap loop for every nonzero row contribution. The alternative in the benchmark directory uses native 64-bit atomic addition and folds the row sums modulo their own primes at checkpoint time on the device. It retains the old artifact format. It uses a checked bound of at most one residue below $2^{30}$ per launched block per row, starts from an unsigned 32-bit value, and folds early if the bound would be exceeded. This tests whether output-row contention, rather than shared-bin width alone, is the better place to spend the extra device memory. The extra buffers are charged against the existing device cap. The independent integer oracle also checked 196,668 fold cases, including the unsigned boundary, and reconstructed a fold-and-resume test at all three primes.

In the first matched replay the native path reproduced all six cubic artifacts, all embedded quadratic rows, and every numerical count and source hash checkpoint field under test. It took 5.146 seconds in CUDA events versus 11.926 seconds for the original, 5.331 versus 8.337 seconds between the two durable commits, and 32.774 versus 38.942 seconds from worker startup to the two-word endpoint. That is 57% less contraction event time and 16% less total elapsed time, for this one replay with the canonical worker running on the same device. The repeat reproduced the same files and semantic fields. Across two runs each, the averaged CUDA event time fell from 12.397 to 5.198 seconds (58% less), the mean wall time from 39.925 to 33.179 seconds (17% less, including setup), and the interval between the two durable word commits from 8.971 to 5.403 seconds (40% less). The [full replay receipt](../results/fk_eq40_20261031/physical-p3-gpu-signed-bins-canary-20261119/native-comparison.json) includes both original and both candidate runs. A small production-kernel fixture exercised colliding blocks, a resumed fold boundary, six field/column lanes and 6,690,816 integer cells. Its output matches under memcheck, synccheck and racecheck, with zero errors and hazards. The heavyweight instrumented replay was superseded after checking its progress, because it contended with the canonical run; the exact full-data replays were already complete.

The path is now available in the source as an explicit opt-in, `ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1`. The default allocates no new buffers. The same compiled binary passed off/on exact replay with the original six artifacts and embedded rows; enabling the path added 428,212,224 resident bytes to the cubic context, within the existing cap. The [off/on receipt](../results/fk_eq40_20261031/physical-p3-gpu-signed-bins-canary-20261119/opt-in-comparison.json) also shows the accelerated contraction when the flag is on. No running production binary has been replaced.

The next end-to-end target is the boundary around the contraction, not the checkpoint disk format. The current word orchestrator constructs a canonical key-major union of signed `i128` coefficients on the host, converts its values separately for the three fields, and feeds the cubic and quadratic contractions in sequence. Exact GPU union/reduction or overlapped staging should be measured against the same checkpoint. Preserve the canonical raw source hash and reduce-count evidence independently of numerical field residues. Moving only the modular conversion without measuring transfers and wall time is not evidence of an improvement.

## Host accounting replay, group 21

A separate shadow run tested fusing the raw source hash and exact per-prime contribution counts into one host pass. Both modes used the same native-atomic CUDA path. Four runs in baseline, candidate, candidate, baseline order processed the same 26,278,297 raw terms and 102 batches, from an authenticated checkpoint at word 402 to word 404. The six cubic artifacts match byte for byte; the embedded quadratic rows, source hash state and raw and reduced counts agree. The [replay receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/paired-repeats.json) records the individual times.

| Stage, average of two | Baseline | Fused host accounting |
|---|---:|---:|
| Raw observer | 1.312 s | 1.013 s |
| Fused cubic CUDA events | 14.609 s | 15.281 s |
| Between durable word commits | 14.628 s | 14.770 s |
| Worker wall time | 50.319 s | 50.930 s |

The host stage used 23% less time, but its absolute saving was 0.30 s and the replay showed no wall-clock benefit. The production worker shared the device throughout, so the small swings outside the observer are not evidence of a regression. Do not promote this change as a throughput improvement. Prioritize the native-atomic path for a verified checkpoint handoff, then measure persistent GPU staging and pipelining against complete wall time, keeping hash and checkpoint equivalence as acceptance criteria.

## Native atomic replay on the larger group-21 slice

A balanced off/on/on/off comparison used one compiled executable, host accounting unchanged, and the same authenticated word-402 input. Each run processed 26,278,297 raw terms in 102 batches before committing word 404. All six cubic files were identical, as were the leading residue rows, raw and reduced counts, and source hash continuations. The accelerated context used 428,212,224 additional resident bytes. The [paired receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group21-native-atomics-paired-repeats.json) preserves all four cases.

| Measurement, average of two | Default GPU | Native atomics |
|---|---:|---:|
| Fused cubic CUDA events | 34.177 s | 14.147 s |
| From first to second durable commit | 23.726 s | 13.848 s |
| Full worker wall, including setup | 69.338 s | 49.487 s |

Native atomics reduced the cubic event time by 58.6%, the durable-commit interval by 41.6%, and total elapsed time by 28.6% here. The 4090 was also running the canonical worker. This reproduces the group-20 direction on a larger actual source stream, without changing the running canonical executable or claiming a full-program wall-time forecast.

## Resume equivalence on the live group-22 checkpoint

The [read-only snapshot receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group22-live-snapshot-receipt.json) authenticates the source process, the word-21 cursor and three partial cubic files for column 31. A four-leg off/on/on/off test on that copy advanced to word 23, processing 12,157,848 raw terms in 94 batches per leg. All three cubic files, all 76,032 Gaussian leading-row entries, the source hashes and contribution counts agree. The [paired receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group22-native-atomics-paired-repeats.json) records:

| Measurement, average of two | Default GPU | Native atomics |
|---|---:|---:|
| Fused cubic CUDA events | 23.146 s | 10.430 s |
| From first to second durable commit | 17.216 s | 10.319 s |
| Full worker wall, including setup | 51.988 s | 38.621 s |

This is 25.7% less wall time and 40.1% less time between the two durable commits on the recorded slice. Both the canonical worker and other device activity were present during the benchmark. The live run was not restarted or modified.

The [separate shadow using the actual production executable](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group22-production-binary-parity.json) also resumed the same snapshot to word 23 and reproduced the exact source state and all output files. The [binary hashes](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group22-binaries.sha256) distinguish the hashes of the live executable and the candidate. The original-executable check is an extra compatibility control, not a third paired timing. The optimization is eligible for an approved checkpoint cutover, not enabled in the existing process. A cutover must reauthenticate the latest saved bundle, confirm the original worker has relinquished all three group locks, and check that the replacement restores the saved word and batch cursors before any new write. Do not replace existing artifacts or enable the two-word shadow limit on a continuing run.

## Full production group 22

The original worker published group 22 after **5,889.982 seconds** elapsed and **3,687.144 seconds** of recorded cubic CUDA events (62.6%). It processed 752 words and 30,276 batches at all three primes. The approximately 36.7 minutes outside the measured contraction are not a CPU-only measurement: they also include the quadratic device folds and other work around the contraction. The [published bundle](../results/fk_eq40_20261031/primal-p3-variance-audit/canonical-three-prime-group22-published-20261119.tar.zst) preserves the terminal timings and all three verified artifact bytes. Group 23 started in the same runner with no optimization cutover. No full-group speedup is inferred from the two-word replays.

## Exact three-column replay of the active group 23

The current three-column shape, ordinals **32, 33 and 34**, was verified on a private copy of the live word-431 checkpoint. The candidate with native atomics off, the candidate with native atomics on, and the actual production executable all processed **21,833,713 raw terms** and **56 batches** to word 433. All **nine cubic files** and **228,096 embedded quadratic Gaussian entries** agree, including the raw source hash and exact count continuations. All three runs followed the same durable batch cursor sequence: 18,516, 18,538, 18,572. A one-batch mutation to the intermediate event was rejected even though the final checkpoint was unchanged.

| Measurement | Candidate, default GPU kernel | Candidate, native atomics |
|---|---:|---:|
| Fused cubic CUDA events | 25.266 s | 9.511 s |
| Between durable commits | 21.359 s | 11.390 s |
| Complete shadow worker wall, including setup | 59.761 s | 44.196 s |

This pair cuts elapsed time **26.0%**, with **46.7% less time between durable commits** and **62.4% less cubic kernel time**. Both timed paths used the same candidate executable, and all three shadows shared the device with the uninterrupted production worker. This is a late-group compatibility and timing sample, not a full-group projection. Tracked persistent device residency increased by 428,212,224 bytes and stayed within the cap.

The [exact receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group23-three-column-replay.json) and [replay archive](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group23-exact-replay.tar.zst) preserve the input snapshot, terminal outputs, checkpoint events and mutation rejection. A separate [word-437 receipt](../results/fk_eq40_20261031/physical-p3-fast-raw-accounting-20261119/group23-owner-verified-snapshot.json) binds the exact production binary, process start ticks, output root and all three kernel lock owners. The hardened copy tool rejected group 22 when invoked with the still-live group-23 owner. An active owner is not cutover readiness: any handoff must reauthenticate the final checkpoint after release, ensure the superseded full-range process cannot take the next group, and not carry the two-word test limit into the continuing worker. Nothing was switched or interrupted.

## Group 27 production-checkpoint replay

The [three-way receipt](../results/fk_eq40_20261031/physical-p3-native-group27-resume-20261120/resume-parity.json) compares the original production binary and both modes of the candidate binary on an authenticated copy of the live word-134 checkpoint, covering columns 41, 42 and 43. The three modes advance exactly 68 batches and 26,590,446 raw terms to word 136. All nine cubic files, embedded quadratic rows, raw accounting, and durable cursor transitions agree. The first comparison command had a runner-directory naming mismatch; the numerical outputs had already finished and were compared without rerunning. The original worker was not touched.

The native mode takes 12.278 s in cubic CUDA events versus 29.490 s for the default mode (58.4% lower), 12.857 s between durable word commits versus 19.814 s (35.1% lower), and 49.313 s worker wall versus 65.402 s (24.6% lower). The original production executable takes 64.531 s in the separate compatibility control. These are shared-device, two-word measurements. They do not infer the wall time of all 752 words or measure CPU-only time.

The [instrumented replay](physical-fk-p3-word-telemetry-20261120.md) on that exact checkpoint partitions 31.380 s of native word computation and checkpoint time. Cubic and quadratic device events account for 81%; raw accounting, lane reduction and union construction account for 5.5%. The serial quadratic consumer alone accounts for 29%. This makes a common three-prime quadratic traversal a higher-value test than removing its output transfers or the remaining host reduction in isolation.
