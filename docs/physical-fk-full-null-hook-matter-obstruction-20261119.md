# Exact vector-only gauge kernel of the matched Riemann and hook operators

19 November 2026. This is a result for the matched dual-typed frame \(H_{320}\oplus\Psi\), the two literal hooks, and the strict regular weight-three \(A_3\) extraction. At every grade, the source with zero metric curvature, \(X_2\), and \(X_5\) is pure vector gauge. Consequently it cannot produce the nonzero physical transverse three-form at the top exterior degree. The argument includes every source radical degree, not just 15 and 16.

## The complete grade

Fix \(p=e^0+e^1\). The sixteen active derivatives have boost-dilation weight zero; the sixteen radical derivatives have weight two and raise exterior degree by one. The frame boost weights are \(3,1,-1,-3\). For a normalized strict physical matter output in exterior degree 16, the source \(H\) must have total grade 29 since the strict \(H\)-to-\(A_3\) operator has weight three. The table lists all frame entries in that grade:

| Exterior degree | Frame weight | Exact leading condition |
|---:|---:|---|
| 13 | \(+3\) | Both hooks, active derivatives only |
| 14 | \(+1\) | Both hooks after removing the degree-13 vector gauge head |
| 15 | \(-1\) | Both hooks and literal metric after removing the degree-15 metric gradient |
| 16 | \(-3\) | Both hooks after the lower inputs are removed |

The scale has one fewer derivative than \(H\) in both the metric and strict three-form; at this grade it can enter only in exterior degree 15. The metric outputs of this source grade have total weight 30, whereas the normalized transverse metric at exterior degree 16 has total weight 32. Thus the grade-29 contribution of any simultaneous physical lift must have zero *metric curvature*. It need not have zero metric potential until the corresponding vector gauge is removed.

## The higher heads are precisely ordinary vector gauge

The complete \(H_{+3}\) active Fock system has 4,096 columns. Its exact rank is 3,840, and its kernel dimension is 256. The corresponding \(H_{+1}\) system has 36,864 columns, rank 34,560, and kernel dimension 2,304. Each proof reconstructs sixteen selected square minors independently from the original hook operands. They are nonzero modulo 65,537 with \(i\) mapped to 256, proving the same lower bounds over \(\mathbf Q(i)\).

The matching upper bounds are constructive. In the first block, the leading fixed vector gauge along \(p^\sharp\) sends the single parameter to \(11d_s\Xi\) in each of the sixteen free frame coordinates. Every active \(d_s\) is invertible. In the next block take all nine transverse vector parameters. Their projected gauge is injective: if it vanishes, its time component, with no time parameter, forces the trace spinor to vanish by invertibility of \(\Gamma^0\). The remaining transverse equations are \(d_s\Xi^a=0\), again with invertible \(d_s\).

The [exact saturation receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-physical-high-radical-vector-saturation-20261119-v2.json) checks that these leading vector gauges belong to every hook kernel row, verifies their momentum grading, and reproduces all 32 determinants. It also replays all 31,090,829 fixed-null \(X_2,X_5\) vector-gauge coefficients and all eleven literal Eq. (25) metric arrows. The metric variations are \(-11(p\otimes\Xi^\flat+\Xi^\flat\otimes p)\) in that input normalization. The previously certified strict \(A_3\) identity checks all 75,289,830 ordinary vector-gauge coefficients. The strict gravitino is a fixed projection of \(D A_3\) and inherits that identity.

## Eliminate the complete grade, without an ansatz on the head

1. Act on each degree-13 exterior coefficient with the single vector parameter along \(p^\sharp\). Its leading image exhausts the exact \(H_{+3}\) hook kernel. Subtract the full vector gauge, retaining its higher-degree terms. Polynomial action by the derivatives cannot create any lower radical degree.
2. With the degree-13 block absent, repeat at degree 14 using the nine transverse vector parameters. This removes the entire \(H_{+1}\) head and preserves the two hooks and all ordinary curvatures.
3. At degree 15 the literal metric output can be a pure gradient. Since its curvature is zero, the exact ordinary component metric quotient gives \(h=p\otimes\alpha+\alpha\otimes p\). For example \(\alpha_0=h_{00}/2\) and \(\alpha_b=h_{0b}-p_b h_{00}/2\) in this chart. Choose the degree-15 vector parameter to remove this gradient using the already verified metric arrow. It cannot restore the earlier head coefficients. The scale trace and the [corrected active \(H_{-1}\) solve](physical-fk-frozen-null-next-frame-clifford-20261119.md) now force the degree-15 scale and frame to vanish.
4. The remaining degree-16 \(H_{-3}\) sees no earlier inhomogeneous term. The [sixteen literal lowest-frame hook identities](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/null-lowest-frame-hook-20261119.json) each isolate one invertible active derivative and force the whole field to vanish.

These eliminations work coefficientwise on the exterior radical and on every minimal active column. Thus every allowed grade-29 source is the sum of the subtracted vector gauges, and its strict three-form and gravitino curvatures vanish. In particular it cannot give the normalized transverse \(A_{246}=-i\) target coefficient on Fock state 3. Lorentz transport gives the same obstruction on the entire nonzero null orbit.

## All grades and the global polynomial kernel

The elimination is independent of the starting exterior degree. At total frame grade \(g\), the four weights \(+3,+1,-1,-3\) occur at degrees \((g-3)/2,(g-1)/2,(g+1)/2,(g+3)/2\), respectively, omitting any degree outside 0 through 16. The scale occurs only alongside the \(-1\) degree and is killed by the trace after removing the allowed metric gradient. Each gauge subtraction is triangular in exterior degree. If a first or last degree is absent, the corresponding step is simply unnecessary. The receipt enumerates all twenty total grades. This proves, on every complete nonzero null fibre, the exact equality
\[
 \ker\bigl(\mathsf R(h),X_2,X_5\bigr)=\operatorname{im}K_{\mathrm{vec}}.
\]
The vector parameter is unique because its literal metric gradient is injective at nonzero momentum. In particular the stacked map \((h,X_2,X_5)\), with the *literal* metric in place of its Riemann tensor, is injective on the full reference null fibre.

The ordered PBW algebra is free of finite rank as a module over the central polynomial momentum ring \(S=\mathbf Q(i)[p]\). The exact null-fibre injection of \((h,X_2,X_5)\) proves full column rank at the generic point, so its polynomial kernel is zero. The same argument applies over the irreducible null ring \(S/(p^2)\). On either ring an arbitrary polynomial source in \(\ker(\mathsf R(h),X_2,X_5)\) has \(h=p\odot\alpha\) with polynomial \(\alpha\), by the [ordinary metric quotient](physical-fk-ordinary-component-curvature-quotient-20261119.md) applied to each PBW coefficient. Subtract the globally verified vector arrow to set \(h=0\); the stacked injection then forces the remainder to vanish. Thus the same vector-only equality holds **as a polynomial kernel identity** over both rings. Adding the strict \(G_4\) and Rarita curvature rows does not change that kernel because they already annihilate the same vector gauge. This does not assert that the full kernel at the origin, or at every other point after arbitrary base change, is obtained by specializing the polynomial kernel.

## What this does and does not close

This replaces the degree-15/16-only obstruction: no lower radical terms can repair it. The positive strict physical-curvature lift without imposing both hooks remains valid. The obstruction applies to a formulation that requires both frozen hooks to vanish on this physical solution. It does not say that all physical curvature components must vanish on shell, exclude other operators or source spaces, or turn the independent fixed 77-column \(X_5\) test into a complete physical \(F/K\) theorem. In particular the ordinary independent three-form and spinor gauge arrows cannot come from this exact kernel: its only parameters are the eleven vector directions, and their strict matter potentials vanish. This is an all-orders result for the named matched geometric operator, not the requested complete physical gauge quotient or an unrestricted nonexistence theorem.


The [exact Einstein continuation](physical-fk-null-Einstein-hook-equation-kernel-20261119.md) separately classifies the solutions with nonzero metric curvature when both hooks vanish. There is one top-exterior graviton line on each minimal active column. It gives zero strict matter and is eliminated by the coupled physical metric-gravitino equation. This distinction is not implied simply by the vector-only kernel of the curvature operator.
