# P04: mixed-degree W320 repair excluded with archived arrows

**Withdrawn conclusion, 1 November 2026:** The old-gauge RHS omitted the second ordered orientation of off-diagonal symmetric hook1. The claimed nonzero separator RHS becomes zero. Source-column and covariance checks may remain useful, but this note does not establish an exclusion. See the [correction](direct-splitting-p04-symmetric-hook-rhs-correction-20261101.md).


The degree-one-source/degree-zero-return W320 repair and the degree-zero-source/degree-one-return repair each fail separately. Their sum was not excluded by either result. In fact, a reverse-only identity fits both form3 auxiliary copies on a bounded spatial slice. The missing condition is joint compatibility with the archived old gauge image and the remaining auxiliary reverse rows.

At nonnull momentum `p=e0`, allow a linear outer envelope containing:

- all **69 raw Clifford-order** degree-one auxiliary-to-W320 sources followed by the unique degree-zero W320-to-old-A3 return;
- all **nine** constant auxiliary-to-W320 source channels, one per non-scalar auxiliary copy, each followed by either of the **two** spatially active momentum-linear W320-to-old-A3 returns.

This gives **87 columns**. It is an outer relaxation of the coefficient products, so excluding it also excludes any factorized one-W320 or multi-W320 realization inside the stated field and arrow class. Exact small minors show the raw degree-one source orders reach each Spin(11) Hom multiplicity, including the hook sources tested on actual projected-hook inputs. The nine constant sources have nonzero projected images and pass 1,320 selected Lorentz-generator checks. The two first-derivative return tensors pass 1,320 further checks and span the spatial return quotient.

One spatial old-A3 output `(3,4,5)` suffices. The eight selected old-gauge rows and two newly added reverse rows use return charge zero; the two seeded form3-copy1 reverse rows use charges 30 and 21. Together they yield an exact **12-row separator**. Its integer weights are:

| Row | Weight |
| --- | ---: |
| hook1 reverse, input pair `(0,1)`, source charge 14 | 44 |
| form2-copy0 reverse, input `(0,1)`, source charge 14 | 4 |
| form3-copy1 reverse seed 6 | 24 |
| gauge seed 12 | -9 |
| gauge seed 9 | 2 |
| gauge seed 11 | 2 |
| gauge seed 8 | 4 |
| gauge seed 15 | -9 |
| form3-copy1 reverse seed 7 | 32 |
| gauge seed 13 | -9 |
| gauge seed 17 | 4 |
| gauge seed 14 | -9 |

This combination is **zero on all 87 candidate columns** and **-5,488,560 on the prescribed reverse/gauge right-hand side**. The 12 selected rows have exact source rank **11** and augmented rank **12**; the same ranks hold at three primes. A separate arithmetic audit reconstructs the integer separator and detects a one-cell mutation. The decisive form2 and hook1 reverse rows were independently rebuilt from pinned gamma permutations and the archived BF bytes; the eight gauge rows were separately reassembled across all 87 columns. The gauge-row replay shares the underlying Clifford and hook primitives, so it is not a fully independent second physical implementation.

**Result.** No choice of W320 coefficients in this complete stated degree-zero/degree-one source and return class can satisfy these necessary old-gauge and old-three-form reverse-cross equations while retaining the archived old and auxiliary arrows and gauge presentation. The obstruction holds even after allowing the two separately failing paths to cancel each other and after relaxing their bilinear coefficient factorization. It is **not** a scalar-superfield irreducibility theorem, a universal parent nonexistence theorem or an off-shell no-go. A changed gauge complex, modified old or auxiliary arrows, added non-W320 fermions, higher derivative degrees, nonlocal maps or a different parent can evade it.

Evidence: [exact selected physical-row separator](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_raw87_separator_v1.json) SHA `22dbff7233912b5fb483a78c94ba013e6b44f908ba2704d0a2390e96a13937ca`; [independent exact arithmetic](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_raw87_separator_independent_v1.json) SHA `c1bf4bab9041d6b41796de9af689915256dd244f4ad96bfd29490e524a4e3f92`; [independent decisive reverse rows](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_decisive_rows_independent_v1.json) SHA `a474660f02f226495f07567af76857282c533f9755d4d6aef813096815137ea2`; [eight gauge-row replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_joint_gauge_rows_replay_v1.json) SHA `71d03de7eec4db97e01dec7a225bc340efe8319125760991c4b39c02d6a3aaf6`; [raw source Hom span](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_raw69_hom_span_v1.json) SHA `c76c343e1d043243d79f740f0f365d7583bd6856b31f6ccda88adf50614f0a87`; [constant source basis](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_mixed_constant_source_basis_v1.json) SHA `1910597ece3cfb6faf415f31afecaa76ba961dbd18b170b04942cd66e54c06e1`.
