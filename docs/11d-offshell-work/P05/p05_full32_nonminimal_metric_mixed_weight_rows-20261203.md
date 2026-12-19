# Exact mixed degree-five metric relations compatible with the same cubic column

**Result.** An explicit nonzero eight-active/five-radical PBW relation is satisfied for every spectator by the same finite cubic correction used for the sixth radical power. A separate seven-active/five-radical relation is satisfied for a particular extremal spectator component. Both relations have zero genuine gauge parameters because they annihilate the raw metric representative by compact weights. This does not decide the general mixed annihilator or the other spectator components of the seven-active family.

## Literal compact weights and genuine relations

Use \(x=\Phi(\ell^2)\) and \(w=[x]\) in the minimal polynomial complex at the fixed nonzero null momentum. In the pinned Clifford normalization write \(\Gamma(u)=\tfrac12(\Gamma_i+\Gamma_{i+5})\) for the transverse units with \(i=2,3,4,5\), and use \(\Gamma_0/2\) for the remaining transverse unit. The test null rotation is \(N_{\rm spin}=\Gamma(e)\Gamma_k/2\), where \(e\) is the \(i=2\) unit. Define the doubled compact Cartans \(H_1=i\Gamma(f)\Gamma(g)\) on the \(i=3,4\) plane and \(H_2=i\Gamma(f')\Gamma(g')\) on the \(i=5\), remaining-unit plane. All four directions are orthogonal to \(e\). Thus both Cartans commute with the spin rotation and fix the metric input. The checker uses their Gaussian projectors to record actual eight-element and five-element label sets. In each spin half, each of the four joint compact weights \((\pm1,\pm1)\) has dimension four, and eight labels have first weight \(+1\).

Take five \(H_1=+1\) radical labels: the four \((+,+)\) labels and one \((+,-)\) label. Write their ordered product as \(R_J\). Use the eight \(H_1=+1\) active labels for the first product, and omit one \((+,-)\) label for the second:
\[
 a_8=S_1\cdots S_8 R_J,\qquad a_7=S_1\cdots S_7 R_J .
\]
These are actual nonzero elements of the charge algebra. The active charge labels are independent and isotropic for the fixed-\(k\) pairing by compact weights, so the distinct-generator products are nonzero Clifford PBW words. The radical factor is a nonzero exterior word. The total parities are odd for \(a_8\) and even for \(a_7\).

The metric representative has radical count five and compact weight zero. The five radical derivatives leave count zero, and active charges do not change that count. On a raw count-zero ghost-three field there are three active lambda factors and at most eight positive-\(H_1\) active theta factors, hence first weight at most \(3+8=11\). But \(a_8\) has first weight 13 and \(a_7\) has joint weight \((12,4)\). Therefore \(a_8x=a_7x=0\) exactly before quotienting, with the genuine gauge parameters \(\beta_{a_8}=\beta_{a_7}=0\). Their Euler outputs vanish as polynomials, so certainly vanish mod the active quadric. This argument also supplies the entire 448-word seven-active family as raw annihilator elements, without claiming the correction test for all of them. It is distinct from the [pure radical injectivity](p05_full32_nonminimal_metric_pure_degree5_annihilator-20261203.md).

## Same correction and the exact row equations

Use the [length-six cubic-compatible correction](p05_full32_nonminimal_metric_five_radical_euler-20261203.md). In the raw spin spectator tensor write \(\widetilde v\) for its polynomial representative. Choose the rotation-doublet bases inside each simultaneous \(H_1,H_2\) weight: this is possible because the Cartans commute with \(N\), and the fixed nonisotropic rotation identifies the low and high halves. Every determinant replacement then preserves the compact weights, so the resulting tensor has the same weight zero as \(\Theta x\). For a fixed spectator \(\alpha\), the coefficient has the weight of \(\alpha\); in particular its first weight is \(+1\) or \(-1\). The difference
\[
 \Delta_\alpha=\widetilde v_\alpha-\Theta_\alpha x
\]
has radical theta degree at most five for **every** spectator and has the same radical count as \(\Theta_\alpha x\). These facts hold for the full difference, including the omitted lower-theta terms of \(\Theta_\alpha x\), not just the individual determinant replacement terms. After applying \(R_J\), any surviving term of the difference contains no radical theta. The active word cannot reinsert any. There are still exactly three lambda factors, which may now include a radical lambda for the radical spectator, but each has first weight at most one. Thus the first-weight ceiling for the output difference is still 11.

For \(a_8\) the required first weight of \(a_8\Delta_\alpha\) is \(13+\operatorname{wt}_1(\alpha)\ge12\), impossible. This proves \(a_8\widetilde v_\alpha=a_8\Theta_\alpha x\) literally for the **entire** spectator. For \(a_7\), choose \(\alpha\) dual to the selected \((+,-)\) radical label and zero on the other labels in the recorded eigenbasis. Its dual weight is \((-,+)\). The output would have weight \((11,5)\). To reach first weight 11 with three lambdas and no radical theta, all three lambdas must have first weight \(+1\) and all eight first-positive active theta coordinates must be occupied. Those eight active theta coordinates have second weight zero in aggregate (four of each sign), and the lambdas contribute at most three. Second weight 5 is impossible. Therefore \(a_7\widetilde v_\alpha=a_7\Theta_\alpha x\) for this particular spectator. This weight test does not assert the same result for other spectators whose second weight is negative.

Passing to \(W\), the exact identities on these rows are
\[
 a v_\alpha=(\partial_\alpha a)w
\]
because \(ax=0\) and \(\partial_\alpha a=[a,\Theta_\alpha]_{\rm gr}\). The row with eight actives is odd and the one with seven actives is even, so this commutator automatically uses the different signs in the two cases. The same \(v\) satisfies the cubic kernel condition before quotienting; no adjustment is made separately for any charge. The result also preserves all sixth-power relations. On the eight-active family the result is an identity for the full spectator, with the standard propagation to left multiples of the relation. For the seven-active family we have only tested the stated component, not a full spectator-valued relation module. No new raw gauge count, three-form fit, or nine-rotation covariance is inferred.

[Exact compact label receipt](p05_full32_nonminimal_metric_mixed_weight_rows-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_nonminimal_metric_mixed_weight_rows.py).
