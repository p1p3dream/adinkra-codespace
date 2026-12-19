# The literal metric derivative selector forces Einstein on the smooth cone

19 November 2026. Scope: ordinary linearized curvatures, the unchanged matter descendant, and the **additional** literal metric derivative equation below. This does not derive the selector from the frozen source or supply an off-shell formulation.

Let $q=p^2$, $G_4=p\wedge A_3$, $R_\psi=p\wedge\psi$, and write $\mathsf R$ for the pinned linearized Riemann symbol. With the raw charge convention of the [original selector](physical-fk-trace-compensated-null-clifford-20261119.md#the-missing-metric-equation-and-a-gauge-invariant-selector), set
\[
 B_\alpha(\psi)_{ab}=
 (C\Gamma_a)_\alpha\psi_b+(C\Gamma_b)_\alpha\psi_a .
\]
Here $B$ is the unscaled sum; the fixed nonzero selector coefficient $\kappa$ absorbs its symmetrization convention. The extra equation is
\[
 D_\alpha\mathsf R(h)+\kappa\,\mathsf R B_\alpha(\psi)=0 .
\]
The metric and gravitino gauges preserve this equation. For a gravitino gradient $p\epsilon$, the metric response $B_\alpha(p\epsilon)$ is the ordinary metric gradient with parameter $(C\Gamma_a)_\alpha\epsilon$.

## Exact Einstein factorization

Let $\mathcal E_h$ be the Einstein tensor in the literal convention $\operatorname{Ric}(\mathsf R(h))-\frac12\eta\operatorname{tr}\operatorname{Ric}(\mathsf R(h))$. Let $E_b=\Gamma_{b}{}^{cd}p_c\psi_d$ with the triple gamma completely antisymmetrized, not an unprojected product; write $P=\Gamma^a p_a$. Then the following is a polynomial identity in all eleven momenta:
\[
 \mathcal E_{B_\alpha(\psi),ab}=
 \big[C((\Gamma_aP-p_a)E_b+(\Gamma_bP-p_b)E_a)\big]_\alpha .
\]
In the existing Clifford wedge/trace verifier the literal Rarita Euler row is $-2E$. The independent replay compares twice the actual Einstein trace of the literal Riemann against this rescaled Rarita row. It checks **23,232** quadratic momentum and vector-spinor columns, with 22,880 nonzero outputs. The eleven evaluations $e_i$ and the 55 evaluations $e_i+e_j$ determine every homogeneous quadratic coefficient, including mixed terms.

For the symbolic identity, let $T=\Gamma^a\psi_a$ and $S=PT-p^a\psi_a$. Then $E_b=P\psi_b-p_bT+\Gamma_b S$, $\Gamma^bE_b=9S$, and $p^bE_b=0$. Anticommuting $P$ past the gamma matrices in the traced Riemann expression gives the two displayed Rarita terms plus $2\eta_{ab}PS$ in the Ricci tensor, all paired with the same $C$. Its scalar trace is $4PS$, with the same pairing, so the trace term cancels in Einstein. No gauge choice or division by $p^2$ is used.

Tracing the selector therefore implies $D_\alpha\mathcal E_h=0$ whenever $E=0$. Taking the derivative brackets gives $p_\mu\mathcal E_h=0$ for all eleven components: the coefficient matrices of the linear translation bracket are independent by the Clifford trace pairing and the invertibility of the charge matrix. Thus an Einstein defect, if present on a coefficient module still containing the origin, is annihilated by the origin ideal. On a nonzero momentum chart at least one component of $p$ is a unit, so the ordinary Einstein equation follows.

## Common mass-shell support on a nonzero chart

The [descendant Smith and Euler certificates](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md) already give $qG_4=qR_\psi=0$ and both matter Euler equations near the smooth null cone, including on coefficient modules with nilpotent momentum action. On a chart with $p(n)$ a unit, replace $\psi$ by $\iota_n R_\psi/p(n)$ modulo a gravitino gradient. Hence $\mathsf R B_\alpha(\psi)$ factors through the ordinary Rarita curl on this chart. Multiplying the selector by $q$ gives $D_\alpha(q\mathsf R(h))=0$ for every derivative. Their brackets again imply $q\mathsf R(h)=0$ on the chart. This proves simple mass-shell support for the ordinary graviton, four-form and gravitino curvatures, as well as the three ordinary Euler equations, without imposing a separate Einstein equation. An exact null check includes all 4,096 pairings between the 32 derivatives and the 128 physical Rarita basis elements, and all 11,264 coordinate gauge checks.

Off the cone on the generic nonnull open set, the unchanged matter descendant gives zero matter curvature, so the selector forces the ordinary metric curvature to vanish as well. In particular, if both identities are required **off shell** as polynomial operator identities on an unconstrained parent, all three ordinary curvature operators are zero by polynomial continuation. This conclusion is independent of the 77-column parametrization but conditional on the added selector and the unchanged descendant. It is not a no-go for modifications of either identity or for a parent constrained to an on-shell module.

## The origin obstruction survives

Over $\mathbf Q(i)[t]/(t^3)$, at $p=t e^0$, set $\psi=A_3=0$ and let $h$ be theta-independent. Then $\mathsf R(h)$ has order $t^2$. The only derivative term acting on it comes from the translation multiplication piece of $D$, of order $t$, so the selector is satisfied modulo $t^3$. The Einstein defect need not vanish: its order-$t^2$ coefficient has exact rank **55** on the 66 constant metric components. This demonstrates the sharp need for the nonzero-momentum qualification even if both matter equations are separately imposed at the origin.

The [two earlier origin jets](physical-fk-unchanged-descendant-origin-20261119.md) violating Rarita and Maxwell also satisfy the new selector with $h=0$: $\mathsf R B_\alpha(\psi)$ has order at least $t^2$ in the first jet and $t^3$ in the second, exactly their truncation bounds. These examples use literal ordinary potentials in the target complex. They are not asserted to be attainable from the frozen source.

## Sharp graviton bounds on momentum lines

The [symbolic matter line calculation](physical-fk-unchanged-descendant-line-scheme-20261119.md) gives $tE_\psi=0$ on every line $p=t n$ with $n\ne0$, even when $t$ is not invertible or injective. The coefficients $(\Gamma_a P-p_a)$ in the Einstein factorization contain an explicit factor of $t$, so $D_\alpha\mathcal E_h=0$ already over the unsaturated line. The bracket yields **$t\mathcal E_h=0$**. The theta-independent metric jet proves sharpness: its order-two Einstein coefficient has rank 55 in a nonnull direction and rank 11 in a null direction.

On a nonnull line there is also a sharp curvature bound **$t\mathsf R(h)=0$**. The matter result $t R_\psi=0$ says $t^2\psi_\perp=0$ in the fixed vector chart of $n$, with no division by $t$. The remainder $\psi-\psi_\perp$ is along $n$, and its $B_\alpha$ response is a metric gradient with respect to $n$. Thus the full $t^2\mathsf R_n B_\alpha(\psi)$ is zero, and the selector kills $D_\alpha\mathsf R(h)$ itself. Taking the bracket again proves the claimed bound; the same nonnull metric jet shows that $\mathsf R(h)$ need not vanish. These are exact statements for symbolic lines, not an identification of the multivariate scheme at the origin.

[Exact replay receipt](../results/fk_eq40_20261031/physical-component-curvature-quotient-20261119/metric-selector-forces-Einstein-smooth-null.json). Reproduce with `python3 scripts/fk/verify_metric_selector_forces_Einstein.py results/fk_eq40_20261031 OUTPUT`.

The [global metric-selector bound](physical-fk-metric-selector-global-vertex-bound-20261120.md) extends the smooth-cone and line implications to arbitrary central coefficient modules: the unchanged descendant and the extra metric selector imply \(\mathfrak m^2 q\mathsf R(h)=0\) and \(q^2\mathsf R(h)=0\) without imposing the Euler equations. This bounds a possible graviton defect at the vertex and does not furnish the missing off-shell gauge map.
