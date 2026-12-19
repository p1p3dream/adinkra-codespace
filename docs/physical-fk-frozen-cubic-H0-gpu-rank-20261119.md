# Exact cubic Maxwell H0 rank on the RTX 4090

19 November 2026. The direct path started from the complete literal sparse raising matrix for doubled B5 weight `(4,2,2,2,0)`: 968,750 rows, 356,726 columns and 3,517,527 signed integer entries. It bypassed the rational precompression used by the basis solver. Residue packing took 0.23 seconds, compiled sparse pivoting and tail export 7.51 seconds, and CUDA row sketch and rank 2.63 seconds. Total: **10.37 seconds** from the staged literal input. The canonical three-prime contraction ran on the same 4090 throughout.

The sparse pivots contributed 338,726 and the GPU sketch contributed 17,972, proving a rank lower bound of **356,698**. Every sketch row is a finite-field linear combination of tail rows, so it can never overstate the rank. The independently computed Weyl character gives 28 highest-weight vectors at this weight in characteristic zero, i.e. the rank ceiling is also 356,698. The exact characteristic-zero nullity is **28**. This proves the dimension, not the 28 exact kernel vectors, a physical lift, or irreducibility.

## Comparison from identical precompressed inputs

| Cutoff for GPU handoff | Sparse prep wall | CUDA executable wall | Total wall | Rank |
|---:|---:|---:|---:|---:|
| 12,000 | 11.285 s | 1.233 s | 12.518 s | 239,143 |
| 18,000 | 6.820 s | 2.603 s | 9.423 s | 239,143 |
| 24,000 | 5.160 s | 3.779 s | 8.939 s | 239,143 |
| CPU-only compiled sparse pivoting | 96.655 s | none | 96.655 s | 239,143 |

The best measured hybrid setting was **10.8 times faster** than the matched compiled single-thread sparse CPU run on Stonkbot. Both received the same precompressed coordinates. These are measurements with a concurrent GPU workload, not isolated peak hardware comparisons.

This is a rank comparison from staged inputs, not a timing for construction of the literal matrices or for reconstruction of the characteristic-zero basis. The CPU part of the hybrid path is the irregular sparse elimination; CUDA handles both the row sketch and the dense modular elimination without an intermediate host transfer. Densifying the original literal matrix would use about 691 GB just for the unsigned 16-bit entries. The first phase keeps the data sparse until the GPU handoff.

The independent checker replays each pivot/tail split on six controls and checks the entire device-sketch array against independently computed exact CPU residues. The replay exits on any reported device memory error. In a second literal case, H2, both compiled sparse CPU elimination and the hybrid path returned rank 32,978, consistent with the independently verified rational 36-vector frame. From the same staged H2 input the timings were 2.30 seconds for the compiled sparse CPU rank and 0.61 seconds for the hybrid rank.

## Replay

Build `scripts/fk/peel_frozen_sparse_gpu_rank.cc` with C++17 and optimization. Build `cuda/fk_sparse_prime_sketch_rank.cu` and `cuda/fk_g27_cartan_rank.cu` together with `-DFK_RANK_DEVICE_ONLY -arch=sm_89 -lcublas`. Use `scripts/fk/stage_frozen_sparse_prime_rank.py stage.json H0 raw.coo` on the archived literal stage. Run `peel 968750 356726 raw.coo 18000 tail.coo`, then `gpu_sketch257 324103 18000 tail.coo 18512 924113 17972`. The sketch uses four seeded row-combination lanes. If a run fails to reach 17,972, its lower bound still holds but it does not prove the upper bound.

The [rank receipts and staged inputs](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-cubic-H0-GPU-rank-20261119/) preserve the tested shapes, hashes and raw timings.

## The exact 28-vector frame is now complete

A second calculation constructs all 28 vectors, not just their dimension. The GPU projected independent seeded integer vectors into the literal B5 highest space. The first 28 projections have rank 28 modulo 257. Each projection was replayed over the rationals, and the full reduced vector reproduced the GPU byte digest. Independent substitution into the original 968,750 integer raising rows vanishes for all 28 vectors. The signed row bounds and two reconstruction primes per vector make these 27,125,000 substitution checks exact in characteristic zero. With the previous exact dimension bound this is a complete basis. All four cubic frame blocks and the independent scale block now have exact highest-weight kernels, totaling 105 new inputs. Their open-pair transport and full coupled-curvature test are separate.

[Exact basis and verified projected plans](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-cubic-H0-GPU-projector-frame-20261119/).
