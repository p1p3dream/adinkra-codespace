# Exact three-prime coefficient packing on the 4090

20 November 2026. An isolated CUDA canary moves the cubic worker's signed 128-bit, three-prime coefficient conversion onto the 4090. The [standalone kernel](../cuda/fk_p3_three_prime_i128_pack_canary.cu) leaves both existing workers unchanged. It emits the same key-major, prime-then-column layout used by the cubic contraction.

## Exact arithmetic and repeatability

For each pinned prime \(P=2^{30}-\delta\), use \(2^{30}=\delta\bmod P\) and \(2^{32}=4\delta\bmod P\). A four-limb Horner reduction therefore needs only two power-of-two folds and a conditional subtraction per 32-bit limb. The largest Horner intermediate is less than \(2^{39}\) for all three primes. A negative signed input is corrected by subtracting \(2^{128}\bmod P\) from its unsigned reduction. This uses integer arithmetic only.

The canary read the authenticated raw source capture for column 1, at full length **1,069,068 records** for width three. The source SHA matches the previously sealed literal export. The three width layouts group successive coefficients from that capture; they are **not** a recording of the production multi-column union. Every replay also used 18,386 synthetic controls, including the signed extrema, offsets around powers of two and prime multiples, and arbitrary 128-bit words. Widths one, two and three matched the signed CPU remainder reference byte for byte. The full width-three case checked **3,262,365 residues**. A small separate GPU memcheck returned zero errors.

## Measured timings

The RTX 4090 was shared with the two continuing cubic jobs. Times are medians, using three CPU trials and five GPU trials. They exclude file reading, fixed context initialization and host packing of the capture.

| Width | Actual records | CPU conversion | GPU upload and conversion | GPU round trip |
|---|---:|---:|---:|---:|
| 1 | 262,144 | 2.25 ms | 2.10 ms | 2.27 ms |
| 2 | 1,048,576 | 7.96 ms | 4.38 ms | 4.90 ms |
| 3 | 1,069,068 | 7.84 ms | 3.68 ms | 4.21 ms |

The measured stage benefits from a large batch. It does not show a win for the smaller width-one round trip, and it is not an end-to-end production speedup. Moving the conversion increases its upload from 12 residue bytes to 16 raw bytes per coefficient, but leaves the converted data resident for a device consumer. The next integration test must retain the original worker's deterministic hashes, residue counts, memory caps and byte-identical checkpoint outputs. The quadratic folds and source traversal have not been moved by this canary.

[Exact timings, input hashes, and sanitizer logs](../results/fk_eq40_20261031/physical-p3-gpu-i128-pack-canary-20261120/).
