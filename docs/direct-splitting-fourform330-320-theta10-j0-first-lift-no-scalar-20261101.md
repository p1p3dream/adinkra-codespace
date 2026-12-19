# Strict fourform 330: degree-ten radical-zero scalar cannot first-lift

## Scoped theorem

For the complete 650-dimensional Spin(9)-invariant degree-ten source space of the strict fourform 330 parent, any source that admits a regular first lift through the projected first-\(D\) constraint has **zero radical-zero scalar coordinate** under \(L_{330}\). This is stronger than failure of the displayed 19-term witness, but it does **not** exclude the other 16 scalar target coordinates or higher leading degrees.

## Exact rowspace certificate

The [complete zero-momentum symbol matrix](../results/direct_splitting_fourform330_d1_20261031/theta10_full_symbol_rank.json), SHA `2d62c07897018a36d67659289961ffde0528835a454a4d935adef03b20d6a16c`, has 650 invariant source columns and 1,320 real target rows, with exact rank 597. The [degree-twelve necessary correction matrix](../results/direct_splitting_fourform330_d1_20261031/theta12_necessary_j012_rank.json), SHA `848c3915d95264810bb8058c17e336da39080fa8a793fd898ee96a4b8253f075`, has rank 77 on 160 real rows encoding 80 **complex** invariant \(j=0,1,2\) target coordinates. In this ABI the 80 imaginary rows vanish, leaving an active 80-real-row block. Its [three-dimensional exact active-block cokernel](../results/direct_splitting_fourform330_d1_20261031/theta12_necessary_j012_cokernel.json), SHA `d2ca07b8ad0b665a648e36418d003bcd4852ffd28c032a3b68bbf7630ca8aafa`, supplies necessary first-lift obstructions.

Momentum multiplication by \(C\!\not p\,\theta\) preserves radical grade in the fixed split null frame. Its pullback against those three cokernel rows was evaluated on every degree-ten source channel; only the 64 channels of radical degree 0 to 2 can contribute. The [whole-source exact rowspace receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_whole_first_lift_rowspace.json), SHA `0578c3328d4238901893e8511b75aeaa8e68e71d70a9942ab5d98550b7754974`, gives
\[
\operatorname{rank}(d_0)=597,\quad
\operatorname{rank}(d_0,\text{three lift obstructions})=598,\quad
\operatorname{rank}(d_0,\text{three lift obstructions},L_{j=0})=598.
\]
Thus the radical-zero scalar row lies in the span of the complete zero-momentum constraint rows and the necessary first-lift obstruction rows. The [independent exact audit](../results/direct_splitting_fourform330_d1_20261031/theta10_whole_first_lift_rowspace_independent_audit.json), SHA `e1e72e9ada2ae6024cae80a03b1bb964d25de4ad69c84d3c3e214967a9bb3d6c`, separately reconstructs all 64 momentum columns, all three pullbacks and these rational ranks. It checks that the displayed 19-term source reproduces the independently computed physical momentum defect after its exact integer normalization.

If a noninvariant source retained an invariant scalar coordinate and solved the equivariant constraint, Spin(9) averaging would preserve that scalar and the regular first-lift equations, producing an invariant counterexample. Hence the rowspace identity applies to arbitrary regular sources for this one scalar coordinate.

## Boundary

The other 16 Spin(9)-scalar coordinates in the degree-eight \(L_{330}\) target remain untested here. The result assumes regular/local momentum expansion and the fixed \(P_{320}D\) constraint. It does not establish absence of every scalar-retaining degree-ten source, strict \(C_\sigma\) membership, an intrinsic \(\widehat F\) head, or a physical quotient.
