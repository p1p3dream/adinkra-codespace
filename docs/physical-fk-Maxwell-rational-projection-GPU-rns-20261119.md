# Exact rational projection with four GPU residue fields

19 November 2026. An actual degree-21 Maxwell receiving vector with 964,706 coordinates was reproduced over the rationals using four RTX 4090 projection passes and bounded integer reconstruction. Both runs independently verified the exact five simple-raising equations and compared every rational coefficient to the direct multiple-precision CPU result. A one-coefficient mutation was rejected by the exact raising check.

The four primes are 65521, 65519, 65497 and 65479. Each unsigned product and each per-coordinate reduction has a checked bound; the four-prime product fits an unsigned 64-bit integer. Projection uses ordinary exact CUDA modular arithmetic. The host reconstructs signed integral numerators from the four sorted coefficient streams after multiplying by the shared denominator. For this trial the denominator came from other seeds in the same block, not from the benchmarked seed. It is not a universal bound, so the exact raising and coefficient or certified reference check cannot be skipped. No result from a failed proposed lift is used.

| Matched pair on Stonkbot | Direct exact CPU | GPU fields, CRT, and exact raising |
|---|---:|---:|
| CPU then GPU | 43.74 s | 8.03 s |
| GPU then CPU | 47.12 s | 7.42 s |

Both timings include startup and complete vector export. The GPU lane also includes CRT and a separate exact raising replay. The GPU method was **about 5.9 times faster** on this input across two runs. Denominator calibration was not timed. The canonical cubic worker and other field replays shared the hardware. This comparison is for one rational projection, not the complete physical F/K workflow.

[Reconstruction plans, exact-control hashes and timing receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-Maxwell-H21-rational-GPU-rns-20261119/).
