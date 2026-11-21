# Covariant B5 source repair and the 77-column scalar candidate

19 November 2026.

The legacy reciprocal stream for eight columns (zero-based 15 through 22) used Cartesian diagonal momentum coefficients as though they were B5 weight coordinates. A highest H state with doubled weight [3,1,1,1,1] acquired an inadmissible [7,1,1,1,1] term. The earlier rank-77 minors remain valid for the literal archived matrix, but the free-five-form minor is not a theorem about the covariant source family.

The repair solves the exact raising equations in the symmetric square of the vector tensored with the (10001) source. The kernel has dimension two. Its trace direction is
\[
4p_0p_1-4p_2p_3+4p_4p_5-4p_6p_7+4p_8p_9-p_{10}^2 .
\]
The other direction is trace-free in the contravariant symmetric-monomial pairing. Both annihilate the five raising operators. The trace has six weighted momentum terms on one PBW word; the trace-free direction has 40 on 35 words. The remaining 69 source columns were not changed.

## Corrected rank

| Test on the actual highest X5 readout | Leading rank | Cubic increment | Joint modular rank |
|---|---:|---:|---:|
| Unrestricted vector source | 38 | 38 | 76 |
| Freely parameterized two-form | 58 | 17 | 75 |
| Freely parameterized five-form | 64 | 12 | 76 |
| Free two- and five-form, with or without the conservative transverse vector slice | 64 | 12 | 76 |
| All six source laws, including scalar-changing ones | 70 | 7 | 77 |

All three fields agree. The projected scalar-preserving rank has one candidate,
\[
8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18},
\]
in zero-based column ordinals. The quartic Cartesian rows and the lowest scalar-form and transverse Koszul bands were evaluated over all six columns in that support. They leave the same modular line at each prime. The exact operator verification below makes this the unique scalar-preserving line for the corrected X5 test. It does not establish an ordinary physical gauge lift. The all-six result still proves characteristic-zero rank 77 for that stronger condition.

Artifacts are under `results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/`: `source-10001-B5-reciprocal-correction-20261119.json`, `B5-10001-correction/whole-covariant-77-refined-rank.json`, and `B5-10001-correction/combined-scalar-candidate-refined.json`.

## Exact proof and hardware replay

The actual highest X5 row of the candidate factors in the polynomial PBW algebra through the scalar readout, with a nonzero multiplier. The two entire residual bands vanished at all three primes. The independent integer numerator bound is 4,214,404,626,432 after clearing a common denominator of 80, below the product of the three admissible primes, 1,237,939,754,513,789,092,862,975,371. This proves characteristic-zero vanishing coefficient by coefficient. The 10,010 nonzero multiplier residues at each prime certify that the operator is not identically zero. Exact X5 equivariance and cyclicity of the pinned highest covector transport this factorization to the matched X5 orbit. The conclusion is specific to the scalar-preserving source laws and the matched X5 readout.

The native reference regenerated and authenticated all six ordered source transcripts from the certified maps. The CUDA implementation used those same six transcripts, a total of 13,713,726 terms, and accumulated every residual row without a sketch. The standalone seal checks the raw byte digests against the independent reference. A change to one raw coefficient produces both a leading and a cubic residual at every prime.

On stonkbot, from identical exported inputs and across three trials, the median was **0.375 s CUDA vs 2.969 s on the Ryzen 7950X3D** using an optimized three-thread CPU baseline, one thread per prime. This is **7.9x** faster on this workload, including reading the source files and device transfer. CUDA kernels took roughly 80 ms across the three primes. Source PBW generation, export, and the separate independent regeneration check are outside this benchmark. The earlier six-column projected GPU refinement took 17 seconds including its own setup and source traversal. It is not the same test.

The proof and performance artifacts are `B5-10001-correction/exact-candidate-ordinary-X5-no-sketch.json` and `B5-10001-correction/cuda-uncompressed-replay/sealed-with-benchmark.json`.

## Ordinary metric route

The exact Cartesian-to-primal translation comparison verifies 11,264 bracket entries. The ordinary highest Weyl row is the sectional curvature in the orthogonal complex null plane with directions $x=e_0-e_1$ and $y=e_2-i e_3$. Its literal metric formula is $h_{yy}p_0^2+2i h_{xy}p_0p_2-h_{xx}p_2^2$. The raw PBW readout includes 56 reciprocal routes and reaches depth 12. The first actual-column replay passed the basis and operation-order checks at null, timelike, and spacelike momentum. Its individual Weyl responses were all zero, not a nonzero matrix or an independent proof of gauge descent. At pure $p_0$, 2,177 of the 32,691 source PBW words can contribute; the trace-path columns require nonnull checks.

On each of the three rational momentum fibres, the ordinary metric Weyl map has rank 54 on 66 metric components. Its twelve kernel directions are the eleven ordinary gradients and one independent metric scale. Over the complex momentum space, orthogonal covariance gives the same statement on all nonzero fibres (null and nonnull). The unique gradient and scale coefficients extend across the vertex by normality, both over the polynomial ring and over the normal null quadric. Thus this gives the ordinary metric quotient by diffeomorphisms and scale. It does not supply independent ordinary matter gauge arrows. The [subsequent full ordinary Weyl replay and coupled null Euler test](physical-fk-x5-survivor-ordinary-euler-exclusion-20261119.md) shows that this particular candidate has no nonzero physical curvature.
