# Exact Maxwell witness through the first coupled matter band

19 November 2026. The frozen 71-input Maxwell matter packet has a normalized polynomial witness satisfying the **entire degree-31 Maxwell–Rarita descendant**, the two upper Maxwell Euler bands, the degree-31 Rarita Euler row and all three tested metric bands. The earlier metric-free top witness alone failed the descendant. An exact correction in the lower source slots repairs it without changing the upper input proportions.

## Literal source on the open covariant pair

The 71 source inputs and open-pair completeness argument are in the [recoupled metric calculation](physical-fk-frozen-null-Maxwell-recoupled-metric-20261119.md). The new calculation expands the full literal \(A_3\) operator through Weyl exterior degrees 32 and 30 at \(p_7=1,\ p_8=i\). It includes the principal cubic terms, all one- and two-contraction routes that reach the band, the explicit \(pD H\) terms, and the quadratic and contracted constant scale terms. The derivative of these two bands supplies the complete degree-31 row of \(p\wedge\Pi_{\rm prim} C^{-1}D A_3\).

The source stage records 60,892 occupied Weyl coordinates. An independent antisymmetrized Clifford multiplication checks all **47,413** operator words on 14 complete source slices. Independently compiled operator slices agree in **9,587,622** signed modular entries, including the constant scale coefficient. The three-form top prediction for the previous witness also matches its eight nonzero components at the open pair.

## Device calculation and exact reconstruction

The 4090 performs the Cartan wedge transform, literal source contraction and sparse descendant application. Tensor-core tiles accumulate exact signed integers in FP32 under a checked bound; reduced precision and TF32 are disabled. The entire calculation was replayed at 17 distinct primes, both embeddings of \(i\) at each prime. The prime product has 123 bits versus a conservative 117-bit numerator bound. Exact reconstruction therefore determines the Gaussian coefficients, not just their ranks.

The descendant has **17,792 nonzero coefficient rows and exact rank four**. The exact row-space certificate checks all **1,263,232** coefficients in those rows. The preceding metric rank is nine, and the joined device ranks are 13 and 14 before and after imposing Maxwell normalization. The old metric-free witness is nonzero in all 17,792 recorded descendant rows. The replacement keeps its normalized upper part and adds ten lower source terms.

| Constraint set | Exact rank |
|---|---:|
| Metric bands 32, 30 and 28 | 9 |
| Full unchanged matter descendant, PBW degree 31 | 4 |
| Joint metric and descendant | 13 |
| Joint, including the top Maxwell normalization | 14 |
| Maxwell Euler, degrees 32 and 30 | 0 |
| Rarita Euler, degree 31 | 1, contained in the descendant row space |

The 71-dimensional test therefore leaves a **57-dimensional normalized affine space**, with a concrete nonzero witness. The ordinary Euler replay matches the original descendant residue files on all 34 field embeddings. It contributes no extra constraint. Neither the metric selector for the combined selected output nor any lower descendant band is inferred from this rank.

## Next exact rows

The next step adds \(G_{28}\), \(R_{\psi,29}\), the degree-29 descendant and the unwanted metric band \(\mathsf R_{26}\). On the source side \(H_{25}\) and \(\Psi_{26}\) enter with momentum coefficient degree three. The independent recoupled character count gives **104** new frame maps and **one** new scale map, for **176** total covariant inputs. The upper-band constraints and witness are available as exact data for that lift test.

[Exact seal and replay package](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-first-coupled-band-20261119/). This is a partial exact-shell Maxwell lift. It does not construct off-shell \(K\) or settle the frozen 77-column quotient.
