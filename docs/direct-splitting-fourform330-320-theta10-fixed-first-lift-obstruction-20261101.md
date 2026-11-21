# Strict fourform 330: fixed degree-ten symbol fails its first lift

## Scoped theorem

Let \(A_{10}\) be the explicit 19-term Spin(9)-invariant, scalar-positive, zero-momentum symbol in the [degree-ten witness note](direct-splitting-fourform330-320-theta10-p0-symbol-witness-20261101.md). In the fixed split null direction, there is **no regular degree-twelve correction** \(A_{12}\) satisfying
\[
P_{320}\partial_\theta A_{12}=-P_{320}(C\!\not p\,\theta)A_{10}
\]
at first order in momentum. This excludes a first lift of **that displayed symbol**, not every degree-ten source. It does not imply a global off-shell or physical-quotient no-go.

## Complete necessary block and exact separator

The [degree-twelve inventory](../results/direct_splitting_fourform330_d1_20261031/theta12_lift_preflight.json), SHA `076b40140fd9967d5a607bff15098fcf1d7b30aa3be191e357e20937cebe1279`, has 1,065 invariant correction channels and 1,200 degree-eleven target singlets. The displayed \(A_{10}\) has radical grades \(k=0,1,2\). Momentum multiplication preserves radical grade because all 16 nonzero \(C\!\not p\) entries have active spinor labels. Thus its defect lies in \(j=0,1,2\). Only correction grades \(k=0,1,2,3\), totaling 120 invariant channels, can enter these target grades; all higher correction grades are irrelevant to this **necessary** projection.

Exact Spin(9) highest bases for those 120 channels were built from complete B4 character multiplicities. The sparse \(k=2,3\) kernels use two-prime CRT rational reconstruction, unique coefficient bounds, and exact residual checks on every raising row. The 80 complex target coordinates use all five nonzero \(j=0,1,2\) \(W_{320}\) exterior highest sectors with nondegenerate singleton pivots and the invariant \(W_{320}\) bilinear pairing. The [independent target audit](../results/direct_splitting_fourform330_d1_20261031/theta11_full_j012_pair_independent_audit.json), SHA `b92e50ced2f932f97e2ecae00874313b961070b67a6a99f44afc39a828a4e560`, reconstructs all 80 coordinates and directly checks the fixed momentum defect against all 37,414,272 physical source records.

The [coupled exact matrix](../results/direct_splitting_fourform330_d1_20261031/theta12_necessary_j012_rank.json), SHA `848c3915d95264810bb8058c17e336da39080fa8a793fd898ee96a4b8253f075`, has 160 real rows and all 120 correction columns. It has rational rank 77; adjoining the fixed defect raises rank to 78. Its explicit 22-row rational separator annihilates every correction column and evaluates the defect to \(-60{,}857{,}153{,}280/29\ne0\). The [independent exact matrix and character audit](../results/direct_splitting_fourform330_d1_20261031/theta12_necessary_j012_independent_audit.json), SHA `0a67bcd23ac3426f2be193a23e34c41f84eb813e861e754ed5becedd1d02c353`, reassembles every cell and reproduces that separator. Separate [direct-forward physical controls](../results/direct_splitting_fourform330_d1_20261031/theta12_k3_126_84p_copy0_physical_independent_audit.json), SHA `a9bf76bce6d937703f99004097ff151dd752522c8c6d88c27aab9f8de39b556a`, independently rebuild both nontrivial \(k=3\) 126 and 84p sources with Hodge pairing and corrected \(RJ\) transport, then match all 60 \(j=2\) paired rows to the adjoint calculation.

Any noninvariant correction solving the invariant first-order equation could be averaged over compact Spin(9) at fixed momentum. Equivariance preserves the equation and regularity, giving an invariant correction. The exact invariant separator therefore excludes arbitrary regular corrections as well, within this fixed parent and constraint.

## Boundary

The result tests only the first momentum coefficient of the displayed \(A_{10}\). A different degree-ten leading symbol, higher leading degree, a nonregular or pole-valued correction, a changed constraint, and a coupled parent remain open. No \(C_\sigma\) membership, intrinsic \(\widehat F\) scalar unit, incoming odd-16 quotient, or global irreducibility is inferred.
