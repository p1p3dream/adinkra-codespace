# P04: first-derivative W320 return cannot repair the fixed old-three-form cross

The degree-zero W320 return obstruction leaves open a momentum-linear return paired with a constant auxiliary-to-W320 source. This is the lowest alternative at the same total momentum degree as the archived auxiliary-to-old-fermion arrow.

The relevant exact Spin(11) Hom counts are one constant `form165 -> W320` source per auxiliary copy and three momentum-linear `W320 -> old A3` returns. One return is `p wedge` a two-form and vanishes on the spatial old-three-form quotient at `p=e0`. The remaining two have explicit covariant gamma representatives: an exterior-interior contraction with `Gamma_p`, and momentum contraction with the W320 vector index. Their spatial projected responses have a nonzero two-by-two determinant **-77**, so they span the complete spatially active return space. A separate 1,320-case Lorentz-generator canary checks both tensors. The constant form3 source uses the archived dual-form and primal-vector variance conventions; 495 selected Lorentz-generator checks pass.

Hold the archived old and auxiliary arrows fixed. At charge pair `(0,0)`, momentum `e0`, and old spatial A3 output `(3,4,5)`, take three form3-copy0 auxiliary inputs. The columns below are responses of the unique constant source followed by the two first-derivative returns, using the integer `11 P320` projector. The last column is the archived old reverse cross `BF_old Y_old`.

| Auxiliary form3 input | Interior return | Momentum contraction | Old reverse cross |
| --- | ---: | ---: | ---: |
| `(0,1,2)` | -9 | 8 | -9/2 |
| `(3,4,5)` | -24 | 3 | -54 |
| `(3,6,7)` | -2 | 3 | 0 |

The exact row combination **-6, 1, 15** annihilates both candidate-return columns and evaluates to **-27** on the old reverse-cross column. The candidate matrix has a nonzero two-by-two minor **-66**. A separate pinned-gamma replay reconstructs all three source rows, both projected returns, the archived BF byte row, and the old Y order contractions with the same result.

**Result.** No coefficients for any number of independent W320 copies, with constant form3-to-W320 sources and momentum-linear W320-to-old-A3 returns, cancel these three necessary reverse-cross cells while the archived old and auxiliary arrows and gauge presentation remain fixed. The temporal input `(0,1,2)` is essential to this compact separator. Its inclusion is required by the fixed field-level diagram and gauge presentation; the purely spatial input rows alone do not give this contradiction. Changed gauge or auxiliary arrows can evade it. So can new fermion representations, different derivative-degree assignments, or more elaborate complexes. No general irreducibility or off-shell nonexistence theorem follows.

Evidence: [exact separator](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_derivative_return_separator_v1.json) SHA `41a4cc03ae38101f4285f8c999750fccff93000af41f9d72e62bb85f43a1f0fd`; [independent pinned-gamma replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_derivative_return_separator_independent_v1.json) SHA `b7907bea7f2d345bf430e5118b8245944a2fd47f144a60d152ea28b3d7ec143a`; [return covariance](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_return_degree1_covariance_v1.json) SHA `84b0c9d4c77a9eb232d91d0a83b25dd012bd8b07fd5340127d14f1b83aed6a52`; [spatial Hom count](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_return_degree1_spatial_kernel_v1.json) SHA `2c16bf1b65d7dcefe663df8a00527c117ae805550cac827fb8bf4ecf030846b4`.
