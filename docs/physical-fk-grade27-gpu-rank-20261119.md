# Exact GPU elimination for the frozen grade-27 source

19 November 2026. The largest actual Cartan sector, doubled weight `(0,0,0,0)`, has 6,720 projected target coordinates and 33,088 source columns. The CPU and RTX 4090 solved the same 444,702,720-byte residue matrix on Stonkbot, while the original cubic GPU worker remained active. Both implementations returned **rank 6,248 over F257** on both repeats.

| Path | Solve | Pack or upload and solve | First run including file read and setup |
|---|---:|---:|---:|
| RTX 4090 | 2.46 to 2.55 s | 2.49 to 2.58 s | 3.17 s |
| FLINT, 16 requested CPU threads | 19.78 to 19.91 s | 19.87 to 20.01 s | 20.03 s |

The accelerator was **7.9 times faster** from already staged input to result, and **6.3 times faster** including file read and startup. These times do not include constructing the algebraic residue matrix. The archived lightweight rank benchmark favored the CPU end to end because it measured 1,344 much smaller blocks and paid cold setup overhead. That result does not extrapolate to this sector.

The elimination uses exact modular pivots and row updates on the device. The input integers for each tensor-core product are represented exactly in FP16; at prime 257 a 32-term dot product is at most 2,097,152, below the exact FP32 integer limit of 16,777,216. Reduced-precision accumulation is expressly disallowed. The resulting integer dot product is reduced modulo the prime. CPU work is file and transfer handling, CUDA orchestration, and synchronizing the number of pivots between panels. Five independent synthetic controls, including zero, skipped pivots, inserted dependence, and full-rank cases, match FLINT. The deficient, multi-panel control also passes device memory and synchronization checks with zero errors.

A separate literal stage and device elimination modulo 509 returned **the same rank 6,248** in the largest sector. Its target rank ceiling is 6,296. The 48-row finite-field deficit is a warning about the high-frame source alone, not a proof of a characteristic-zero deficit or a result for the full source including the lower boost packets.

The [paired raw results and input digest](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/grade27-exact-rank-benchmark-20261119/benchmark.json) preserve separate file load, setup, solve, and transfer/packing timings. The source is `cuda/fk_g27_cartan_rank.cu`; the CPU reference is `scripts/fk/frozen_g27_cartan_cpu_benchmark.c`.

The same device path subsequently evaluated all 45 target-supported Cartan sectors modulo 257. Summed elimination event time was 11.76 seconds, excluding matrix construction, packing, upload, and repeated program setup. The first twenty ranks also matched the independent CPU calculation. Weyl-orbit aggregation gives a grade-27 whole-source rank lower bound of **2,363,904** against a ceiling of **2,366,464**. See the [full rank argument](physical-fk-frozen-null-full-source-grade27-20261119.md#full-target-labels-and-all-cartan-sectors).
