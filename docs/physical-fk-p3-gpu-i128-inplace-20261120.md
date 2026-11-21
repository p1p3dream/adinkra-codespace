# In-place exact coefficient packing on the RTX 4090

20 November 2026. The [in-place CUDA kernel](../cuda/fk_p3_i128_inplace.cuh) operates within the cubic worker's existing 16 bytes per key and column, plus a separate counter array of at most 36 bytes. Each thread consumes the complete key before writing back its three prime residue vectors. A downstream consumer must use a stride of four 32-bit words per column instead of three. Warp ballots and a block reduction count nonzero input exactly for each prime and column. The last block has one active key in each test; inactive threads still participate in the collectives.

The [paired benchmark](../cuda/fk_p3_three_prime_i128_inplace_canary.cu) times two paths from signed coefficients in pageable host memory to CUDA-resident residues and host-visible counts. The reference uses single-thread CPU signed remainders and counts, then uploads the 12-byte packed record. The candidate uploads the 16-byte raw record and returns only the counts to the host. The timing includes those transfers, explicit synchronization, and the counter reset. It excludes device initialization, file reading, and the separate readback of the residue buffer for verification.

| Columns | Actual coefficients | CPU packing and upload, ms | GPU upload, packing, and counts, ms |
|---:|---:|---:|---:|
| 1 | 262,144 | 2.034 | 2.276 |
| 1 | 1,069,068 | 8.147 | 2.464 |
| 2 | 1,048,576 | 8.196 | 3.376 |
| 3 | 262,144 | 2.052 | 0.731 |
| 3 | 1,069,068 | 8.251 | 1.952 |

Medians of eight paired trials, alternating the measurement order. The device was shared with two running cubic jobs. Individual timings varied under contention; the table does not establish a production dispatch threshold. The four large or multicolumn fixtures improved this staging benchmark, including a 4.23-fold improvement for the full three-column fixture. CPU packing still won on the small single-column fixture.

All residues and per-slot counts matched the CPU reference in all five cases. The full three-column comparison covered 3,216,393 residues. Both memcheck and synccheck returned zero errors on a smaller three-column fixture. The source capture was independently hashed before replay. It contains genuine signed coefficients, but the canary groups consecutive coefficients into test keys rather than loading an actual multi-column production union.

## Integrated worker replay

The actual profiled worker now supports `ADYNKRA_P3_GPU_I128_PACK=1` on little-endian systems for one to three active columns. The CUDA conversion and contraction share the staging buffer and stream, and source counts need only 36 additional tracked resident bytes. The worker still validates keys on the host, retains the original zero-input rejection and retains the CPU-packed path by default.

Four private runs used the same compiled binary and the same authenticated group 23 checkpoint, in CPU/GPU/GPU/CPU packing order. Native global atomics were on in both modes and the profiled worker ran from word 431 through 433. Each mode processed 21,833,713 raw terms in 56 batches. All nine cubic files, 228,096 quadratic Gaussian entries, source hash continuations, contribution counts, and the durable batch cursor sequence 18,516, 18,538, 18,572 agree. They also match the independently archived original production run on the same checkpoint.

| Measurement, average of two | CPU packing | GPU packing |
|---|---:|---:|
| Full worker wall, seconds | 49.864 | 51.054 |
| Between durable commits, seconds | 14.507 | 14.752 |

The 4090 was shared throughout. The integrated test shows **exact parity but no wall-time win** for in-place packing on this slice. It does not establish that packing causes a full-worker regression under isolated conditions. Keep this path opt-in, and keep the native accumulation change separate: it already has a measured wall-time benefit. No live worker was replaced, restarted or reconfigured.

[Four-run comparison and original-binary parity seal](/Users/brandon/code/adinkra-codespace/results/fk_eq40_20261031/physical-p3-gpu-i128-inplace-20261120/group23-worker-sealed.json).

[Raw timings, source and binary hashes, and sanitizer receipts](/Users/brandon/code/adinkra-codespace/results/fk_eq40_20261031/physical-p3-gpu-i128-inplace-20261120/).
