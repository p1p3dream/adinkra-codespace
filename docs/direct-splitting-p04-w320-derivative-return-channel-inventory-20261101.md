# P04: first-derivative W320 return inventory

The fixed degree-zero W320-to-old-three-form return has a certified gauge/reverse-cross contradiction. Its first derivative-dependent extension has a small but distinct return space.

At homogeneous momentum degree one, the exact Spin(11) B5 character count is

\[
\dim\operatorname{Hom}_{\mathrm{Spin}(11)}
  (V\otimes S_{32}\otimes W_{320},\Lambda^3 V)=3.
\]

One channel is necessarily of the form `p wedge U`, where `U` is the unique degree-zero equivariant map `S32 tensor W320 -> Lambda2 V`. It has zero output on a spatial three-form row at `p=e0`. Conversely, if a degree-one covariant return has zero spatial projection at one nonnull momentum, covariance makes `p wedge T(p)=0` for every nonnull momentum. Polynomial Koszul exactness in momentum degree one then forces `T(p)=p wedge U`. Consequently the spatially active return quotient is **two-dimensional**. A separate Spin(10) Weyl-alternant check finds four ambient spatial-three-form intertwiners after restriction to the momentum stabilizer, consistent with the two-dimensional covariant image.

The two spatially active maps are now explicit. For a spatial three-form triple `J`, one contracts a W320 vector index into `J` and inserts `Gamma_p` after the remaining two gamma factors. The other contracts momentum with the W320 vector index and applies `C Gamma_J` to the spinor pair. After the exact `11 P320` projection, two cells at `p=e0`, `J=(1,2,3)` and charge zero give the response matrix `[[3,-10],[-8,1]]`, determinant **-77**. The independent upper bound of two makes this a complete spatial basis modulo the pure `p wedge` channel.

The subsequent fixed-arrow test is recorded in the [first-derivative return obstruction](direct-splitting-p04-w320-derivative-return-obstruction-20261101.md). Three exact form3-copy0 reverse-cross rows exclude the constant-source/first-derivative-return W320 repair in that fixed diagram. The other degree-zero auxiliary source coefficients cannot change a row whose input lies in form3 copy0. This does not settle changed arrows or additional fermion irreps. The earlier degree-zero obstruction remains valid in its stated category.

Evidence: [degree-one character inventory](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_return_degree1_inventory_v1.json) SHA `caaa9b4d787c32e8c8cabb3d97b2e8bf3518ddb8a5d54320aca0b614ecb85ab6`; [spatial-kernel proof receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_return_degree1_spatial_kernel_v1.json) SHA `2c16bf1b65d7dcefe663df8a00527c117ae805550cac827fb8bf4ecf030846b4`; [explicit basis receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_return_degree1_explicit_basis_v1.json) SHA `16d57ef10be5907e5857480dc41edb02b3a9aa50705e3dbf81061bee396ee66e`.
