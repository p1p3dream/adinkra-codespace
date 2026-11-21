# Frozen grade-25 null curvature: exact high-frame rank and coupled source bounds

19 November 2026. Scope: the unchanged typed frozen source $H_{320}\oplus\Psi$, pinned nonzero null momentum, neither hook, one minimal active Clifford column. The [whole-source grade-27 result](physical-fk-frozen-null-full-source-grade27-20261119.md) remains separate.

## Exact metric and high-frame matter

The three ordinary metric packets have radical degrees 15, 14 and 13. The literal one-radical triangular lifts reach all 26,296 formal rows, so the [exact metric rank](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-metric-triangular-exact.json) is 6,731,776. The degree-15 top $n\wedge C'$ packet adds exactly 147,456 rows at fixed metric, for a preceding-output base of 6,879,232.

The degree-14 $(T,b)$ packets contain 11,160 formal target rows. On the high $H_{+3}$ source, the [actual radical bank](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-H1-formal-Tb-lift-staged.json) has rank **8,840**. All sixteen left kernels were reconstructed as independent integer annihilators of the literal bank, with total nullity 2,320. This closes the high-frame upper bound, not the full-source upper bound. The high frame preserves the preceding metric and $C'$ outputs.

## Lower-frame correction in the actual Clifford module

At fixed metric and $C'$, the formal lower frame has rank 23,744 across the 37,120 high-cokernel coordinates labeled by an independent active derivative. Treating these labels as independent actual derivatives would be wrong. Acting on one input Fock state sends both labels of each mode to the same output state's occupation flip. Keeping one member of each source XOR pair makes the map from formal labels to actual target slots injective. Thirty-two input Fock states, from an affine binary code and its odd translate, have disjoint one-step output neighborhoods. This gives **379,904** additional actual $(T,b)$ rows.

The GPU then exported an echelon image basis at fixed metric and $C'$ for every XOR class. Pairing the two source classes uses the literal relative phases of the two derivatives in each active mode. The paired update is computed in the cokernel of the first formal image, producing 256 matrices of size 836 by 1,484 instead of re-eliminating the full source. Six direct joins agree with independent elimination; the modified CUDA echelon path passes memory and synchronization checks. The [paired rank certificate](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-paired-Tb-and-U-rank-lower-bound.json) records the resulting whole-source bound. A deficit in this coded restriction is not an obstruction for unrestricted lower-frame inputs.

## Coupled Rarita plan

The classified flat-matter target gives exactly 15,232 formal coordinates for the degree-14 residual $U= P T_9\nabla C_{13}$. Together with the metric and algebraic matter rows this gives the full grade-25 ceiling **13,635,584**.

The [highest-weight inventory](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-highest-weight-preflight.json) reduces the largest joint multiplicity target to **121**. In contrast, just the weight-zero Cartan sector has 61,376 independent target coordinates and has 303,872 $H_{+1}$ and $H_{+3}$ source columns. The exact Spin(9) positive-root projector was calibrated at primes 257 and 509 on the vector, both spinor factors, the actual Fock factor, and the vector-spinor product. The canaries reproduce their Weyl multiplicities, are idempotent, and have zero simple-raising residuals. These are representation and sizing checks, not claims of actual source rank. Any literal projected $U$ gain is counted only after conditioning on the full head and $(T,b)$ ceiling at its highest weight.

## First actual highest-weight curvature ranks

The [four literal source tests](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-highest-literal-first4.json) meet their joint highest-weight ceilings. Their $(h,C',T,b)$ projections have ranks 2, 2, 3 and 3. The corresponding joint ranks with $U$ are 3, 3, 4 and 4. In each sector, the additional copy is therefore an actual $U$ direction independent of all preceding rows. Multiplying by the four Weyl dimensions adds **299,520** rank directions.

All 256 paired-code solves completed. They certify $(T,b)$ rank at least **2,799,176 of 2,856,960** at fixed metric and $C'$, leaving at most **57,784** rows of that packet unaccounted for. These ranks do not assume that the code restriction exhausts the full source. The conditioned $U$ gains lie in a different target packet and add without double counting. The resulting [joint grade-25 interval](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-paired-Tb-and-U-rank-lower-bound.json) is **9,977,928 to 13,635,584**. Neither the full grade-25 kernel nor independent off-shell matter gauge arrows have been constructed.

The [next 24 literal highest-weight sectors](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-highest-literal-next24.json) also attain their joint ceilings, making 28 of 65 matter-containing sectors complete. Across them the independently conditioned $U$ rank lower bound is **2,188,543**, and the best full-source interval is now **11,866,951 to 13,635,584**.

For the remaining 37 sectors, the same exact sparse root maps are serialized as bounded integer CSR actions. The 4090 computes every raise/lower step, combines the ordered projector factors, checks all four simple-root residuals on device, and returns an exact modular rank. Its 777-by-65 [CPU/device control](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-spin9-cuda-canary.json) matches bit for bit with 48 transition matrices, including independent device memory and synchronization checks. That calibration does not predetermine the other actual source ranks.

## Exact full-source closure

The GPU highest-weight run reached the ceiling in 62 of 65 matter-containing sectors. The only residuals were one copy each of the physical Spin(9) types of dimensions 44, 84 and 128. They match the entire 256-dimensional active Fock factor, which suggested looking for one invariant in the lower-frame radical geometry rather than increasing the random sample sizes.

The $H_{-1}$ geometry $V\otimes S\otimes\Lambda^3 S$ has exactly one invariant. Its exact finite-field representative was constructed by the same simple-root-verified projector. The 1,248 nonzero Cartan coefficients in that invariant define one extra source column for each of the three highest Fock states. All transverse-null metric rows of these columns vanish, checked directly on the literal metric; the $n^2$ metric packet is zero by boost support. Thus the three columns preserve the earlier two metric packets. With all the other curvature and metric rows retained, the [augmented GPU joins](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-Hminus1-invariant-GPU.json) raise the three ranks from 38, 69 and 107 to their ceilings of 39, 70 and 108. All 65 matter-containing highest-weight sectors are now complete. Head-only sectors are covered by the independent exact metric and top matter rank. The earlier coded $T,b$ bound was a restriction and is superseded by the full rank result.

| Frozen grade-25 quantity on one minimal active column | Exact dimension |
|---|---:|
| Full typed source | 106,262,528 |
| Joint ordinary curvature rank | **13,635,584** |
| Ordinary curvature kernel | 92,626,944 |
| Ordinary vector gauge image | 5,454,848 |
| Ordinary curvature kernel modulo vector gauge | **87,172,096** |

The [full kernel-dimension certificate](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade25-complete-ordinary-kernel.json) does not enumerate generators or supply independent regular matter gauges. It concerns the pinned nonzero null fibre, not the polynomial off-shell quotient.
