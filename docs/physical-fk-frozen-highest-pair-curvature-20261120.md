# Highest-coefficient compiler and first literal divided curvature joins

20 November 2026. The two quadratic matter comparisons now use the highest coefficient slot directly, instead of storing the whole tensor with the passive physical fibre. The metric and four-form restrictions have been evaluated jointly on **255 Einstein** and **615 Rarita** source directions. The Rarita curl and the normalized universal right-hand sides are not included, and the remaining frame bands are not covered by the partial joins.

## Reduce to one highest coefficient

Write a complementary-pair source value as a Spin(9)-equivariant map from the dual passive fibre into the PBW and frame carrier. The dual is irreducible; evaluation on its highest vector is an isomorphism onto the highest-vector space of that same weight in the carrier. In both pinned bases the readout selects passive slot 16. Thus the four ordinary positive-root equations can be imposed on the single carrier value without reconstructing the other 43 or 127 passive components.

The quadratic polynomial gate remains a separate condition. The fixed-momentum null rotations act trivially on the passive fibre, so every isotropic rotation's cubic power vanishes on the highest coefficient of a polynomial source. Imposing any set of these tests therefore gives an upper bound on the polynomial source dimension. When the tested root and power rows reach the independently counted characteristic-zero rank ceiling, they give the entire polynomial source, even if only one normal direction was tested. No sufficiency claim is made for a selection that fails to reach the ceiling. In scale bands the available first Cartan weights already force the cubic normal power to vanish.

Three published full-tensor canaries were projected onto slot 16 and substituted into every new row at both 257 and 509. They had the same independent dimensions as the new kernels:

| Source band | Full tensor columns | Highest-coefficient columns | Polynomial dimension |
|---|---:|---:|---:|
| Einstein quadratic frame, PBW 29 | 197,376 | 1,936 | 15 |
| Rarita quadratic frame, PBW 30 | 72,832 | 333 | 18 |
| Einstein cubic frame, PBW 31 | 1,664 | 8 | 1 |

The single opposite transverse direction already cuts the Einstein PBW27 frame from 73 to 66 and the Rarita PBW28 frame from 124 to 114 at both primes, reaching the exact polynomial counts. Every quadratic scale band is complete: 10 directions for Einstein and 28 for Rarita.

## Literal metric and four-form pullbacks

The curvature rows are applied to the enclosed source basis by transposing the operator, rather than emitting every curvature on every raw source coordinate. The metric map pulls back through at most 32 PBW predecessor words per selected output mask, using the pinned literal frame plan. The actual metric gradient is annihilated by all selected readouts, checked over Gaussian rationals. The four-form map combines the necessary raw Cartesian forms, applies the literal cubic and linear banks, then transposes the left CAR action. The Cartan readouts use lowered tensor slots, including the time sign. Independent checks replay both the exterior-three transform and the forward/transpose coefficients.

| Packet | Source directions tested | Metric rows | Four-form rows | Exact metric rank | Joint rank, tested fields | Four-form rank after zero metric, tested fields |
|---|---:|---:|---:|---:|---:|---:|
| Einstein | 112 | 68 | 17 | 28 | 36 | 8 |
| Einstein with PBW25 | 255 | 68 | 17 | 42 | 53 | 11 |
| Rarita | 317 | 176 | 42 | 64 | 81 | 17 |
| Rarita with PBW26 | 615 | 176 | 42 | 94 | 120 | 26 |

The metric ranks match the sum of the per-grade upper bounds: each grade is capped by its separating row count and by the source bands within range of the one-charge frame or zero-charge scale operator. Matching the exact rank also permits reduction of its zero kernel at the tested primes. The final two table columns therefore give certified lower bounds in characteristic zero, not claimed exact ranks for the joint maps. The initial joins use both 257 and 509. The extended joins use only 257, the prime of the verified device bases. The little-group counts supply the characteristic-zero upper bounds independently of the field computation.

## GPU basis check and paired timing

The Rarita PBW28 projector used the actual staged (15{,}446	imes136) trial bank and 76 exact sparse root transitions on the RTX 4090. It delivered all 124 ungated highest vectors, then the literal normal gate left 114. Independent substitution checked all 28,304 signed raising and normal rows. An invertible field change of basis reproduced the independently computed CPU source span. The full output, not just rank, was checked.

The larger Rarita PBW26 band uses a 162,979 × 330 trial bank and 108 transitions. The 4090 reached the exact ungated count of 318. Independent substitution checked all **341,918** signed integer rows; the normal rank was 20, leaving all **298** polynomial directions. The verified field basis is the actual input to the expanded curvature join.

The Einstein PBW25 trial similarly reached all **153** ungated directions across 278,728 source coordinates. All **610,604** signed rows were independently checked. The normal rank ten leaves all **143** polynomial directions, then used in the expanded Einstein join.

From identical staged inputs on Stonkbot, the 16-core OpenMP baseline and CUDA each ran twice per band, in CPU/GPU/GPU/CPU order. In each comparison all four projected files were byte-identical:

| Band | CPU projection, mean | CUDA projection, mean | CPU worker wall, mean | CUDA worker wall, mean |
|---|---:|---:|---:|---:|
| Rarita PBW28 | 0.014 s | 0.015 s | 0.03 s | 1.66 s |
| Rarita PBW26 | 0.871 s | 0.196 s | 1.25 s | 1.50 s |

On PBW26 the 4090 did the projector arithmetic **4.5 times faster**, but the cold worker was still slower after setup and transfers. This measures the projector from staged inputs, not literal curvature construction. Existing CUDA jobs shared the device. The measured difference targets startup and device residency, not a blanket CPU or GPU preference.

[Source, curvature and timing receipts](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/). The result refines the [complementary-pair compiler](physical-fk-frozen-opposite-pair-divided-compiler-20261120.md). The uniform exponent remains **2 or 3**, and the independent frozen off-shell gauge arrow remains unresolved.
