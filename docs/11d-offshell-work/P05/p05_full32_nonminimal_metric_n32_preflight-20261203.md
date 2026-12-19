# Bounded factored preflight for the N[3,2] contraction

**Status:** The all-attached conditional contribution is \(46778\bmod65521\), but this is not the full \(N[3,2]\). The independent-axis factorization crosses the angular accumulator guard before any cofactor evaluation. The full switch partial remains \(14564\bmod65521\).

## Count and conditional split

For six and four switches, the only feasible overlaps have three or four doubled slots. Direct mask enumeration gives 3360 and 2520 positional patterns per original seed. The zero-projector choice in the conditional fourth moment alone would take \(4\cdot5880\cdot8649\cdot225=45,770,508,000\) direct axis words on the four folded seeds, before cancellations. This direct expansion was not run.

Condition on \(n\) and expand the three pairings of \(I-nn^{\mathsf T}\) on the second plane, divided by \(8\cdot10\). Splitting into zero, one and two projector choices yields respectively independent axes, one attached pair, or all four second slots attached to \(n\). Choose the actual orthogonal-frame ket order second-plane rotation then first-plane rotation; the original plane rotations commute on that frame. This specifies the order also for each separate conditional term, where the auxiliary axes need not commute. The probe-side angular action uses the adjoint order.

For the all-attached term, the two rotations lie in the same compact three-space spanned by the two longitudinal axes and \(n\). Both source and averaged test are longitudinal SO(2)-fixed, so their matrix coefficient on this three-space depends only on the transported \(n\)-component, namely \(\cos\theta_1\cos\theta_2\). Consequently the entire all-attached contribution is \(3/80\) times the known single-plane function evaluated at that cosine. In \(T=t^2,H=h^2\), its normalized coefficient at \(T^3H^2\) is \((3/80)\cdot10 M_2\), giving \(46778\bmod65521\). This uses the completed single-plane formula, not a new angle calculation.

## Factored zero-projector preflight

Let \(C_A,C_B\) be the two relative Spin(10)/Spin(9) quadratic Casimirs for the first and second longitudinal headings. Exact radial differentiation at identity yields the single-axis coefficient operators on the Spin(9)-fixed sector:
\[
 P_2(C)=15-\frac{10C}{9}+\frac{2C(C-9)}{9\cdot11},\qquad
 P_3(C)=20-\frac{20C}{9}+\frac{8C(C-9)}{9\cdot11}
 -\frac{4C(C-9)(C-20)}{3\cdot9\cdot11\cdot13}.
\]
Here the compact sphere radial operator is \((x^2-1)\partial_x^2+9x\partial_x\); its first three identity derivatives give the three displayed falling factors. The zero-projector term can thus use the ordered \(P_2(C_B),P_3(C_A)\) adjoint action instead of enumerating the two independent axis moments. Its eventual overall conditional factor is \(99/80\).

The bounded prefix folded every angular power by the exact signed Spin(9) subgroup. Starting with four seed terms, \(C_B\) and \(C_B^2\) gave 1,224 and 123,058 terms; the resulting \(P_2(C_B)\) had 122,994. The first \(C_A\) action crossed the 450,000 accumulator guard at a folded flush of 569,907 terms. That is an intermediate accumulator count, not a lower bound on the eventual support after cancellation. No physical cofactor requests were formed, no live cofactor cap was changed, and no later coefficient was started. The one prefix took 0.97 seconds elapsed and maximum RSS 123,338,752 bytes.

A bounded alternative for that arm is to spill each folded angular batch and merge it externally after each of the remaining angular powers, in the same style as the harmonic request stream but before applying \(Tq_0\). The one-attached-pair arm also remains unevaluated; it can be grouped by its independent pair before streaming. Neither continuation was launched.

[Receipt](p05_full32_nonminimal_metric_n32_preflight-20261203.json). Checker: p05_full32_nonminimal_metric_n32_preflight.py and its bounded angular kernel.
