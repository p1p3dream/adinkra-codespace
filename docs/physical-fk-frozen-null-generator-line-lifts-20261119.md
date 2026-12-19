# Minimal frozen physical generators lift on every null line

19 November 2026. Every restriction of a minimal ordinary Maxwell, Rarita or Einstein generator to a single null momentum line has a polynomial lift through the unchanged frozen selected curvature map, including at the origin of that line. The construction also gives the two source weights that exhaust the global test for each generator. This does not give one polynomial lift on the full cone.

## The two homogeneous source packets

Write \(R=k[p]/(p^2)\), \(F_{\rm ord}=(G,R_\psi,\mathsf R)\), and \(J\) for the [global top PBW isomorphism](physical-fk-frozen-null-top-volume-readout-20261119.md) from the selected target to the ordinary Euler curvature module. Use weight 1 for \(D\) and 2 for \(p\). The grading on the selected target is relative: the three weights are \(s,s+1,s+2\). The unchanged matter descendant pairs \(DG\) with \(R_\psi\) by a constant coefficient map. The metric selector pairs \(D\mathsf R\) with a polynomial of weight one momentum times \(R_\psi\). The latter fact holds without a momentum chart: with \(L_a=(C\Gamma_a)_\alpha\) and \(B_{ab}=L_a\psi_b+L_b\psi_a\), the literal metric curl satisfies

\[
 [\mathsf R(B)]_{ab,cd}
  =(p_aL_b-p_bL_a)(R_\psi)_{cd}
   +(p_cL_d-p_dL_c)(R_\psi)_{ab}.
\]

The fixed selector coefficient is unchanged. The [replay](../scripts/fk/seal_frozen_null_generator_line_lifts.py) checks the identity for all 3,025 ordered pairs of exterior index pairs by comparing signed symbolic coefficients. Ordinary Euler and Bianchi rows are also homogeneous. Hence the pure ordinary generator with momentum degree \(d\) has a unique selected inverse under \(J\), with homogeneous weight \(32+2d\) in its named sector. Its other sectors at lower PBW bands need not vanish.

On the literal source, the frame contributes orders \(5,6,5\) to \(G,R_\psi,\mathsf R\), and the independent scale contributes \(4,5,4\). In particular, the three-form operator has terms \(D^3H,pDH,D^2\Psi\), the frozen gravitino is a constant projection of \(D A_3\), and the metric starts with \(DH+\Psi\). The replay authenticates all 45,705 three-form terms and binds the source implementations.

| Generator | Ordinary momentum degree | \(s\) | Matter packet \(H,\Psi\) | Metric packet \(H,\Psi\) |
|---|---:|---:|---:|---:|
| Maxwell | 2 | 36 | 31, 32 | 33, 34 |
| Rarita | 3 | 37 | 32, 33 | 34, 35 |
| Einstein | 4 | 38 | 33, 34 | 35, 36 |

To lift a pure generator globally, take its selected inverse under \(J\) and solve for two source packets. The matter packet must reproduce both matter curvatures and have zero Riemann curvature. The metric packet must reproduce the Riemann curvature and have zero matter curvatures. This is necessary: at the given source weights each cross curvature lies at the wrong output weight, and no other source weight can cancel it in that target sector. Graded pieces outside these two packets can be discarded. This is also sufficient by adding both outputs. The separate packets are not required to solve the coupled selector individually.

## Polynomial continuation on a fixed null line

Fix \(p_*\ne0\) null and set \(p=a p_*\). The [authenticated fibre lift](physical-fk-frozen-physical-A3-socle-20261119.md#the-strict-full-null-physical-lift-including-relative-normalization) comes from a sum of two frame inputs with zero scale. It has zero Riemann on the matter input and zero literal \(A_3\), hence zero matter curvatures, on the metric input. The full output generates the 256-dimensional selected simple module by right active multiplication. Thus right translates and linear combinations of the split input realize any selected output at \(p_*\), preserving the cross-sector zeroes. Take the reference output to be the inverse under \(J\) of the generator evaluated at \(p_*\). If this value vanishes the restricted ordinary generator is identically zero.

Project both reference inputs to the required parity under the spin centre. In the frame \(H\), exterior degree \(r\) is odd for Maxwell and Einstein and even for Rarita, because the frame itself has one spinor index. For the scalar source these parities are reversed. For each term in either packet with source weight \(w\) and PBW degree \(r\), replace its coefficient by \(a^{(w-r)/2}\) times its reference value. The table ensures each exponent is a nonnegative integer for every allowed \(0\le r\le32\).

To check the result on the punctured line put \(a=t^2\). The transport \(D(a)\mapsto tD_*\) preserves the derivative brackets and takes each reweighted packet to \(t^w\) times its reference counterpart. Thus the new \(G,R_\psi,\mathsf R\) scale there by \(t^s,t^{s+1},t^{s+2}\), respectively, after transport. The selected equations remain zero by homogeneity and then vanish identically over \(k[a]\). At the top word this produces exactly \(a^d\) times the ordinary generator at \(p_*\) in the named sector and zero in the other top slots. Lorentz covariance transports the reference fibre argument to any nonzero null direction. Equivalently the result can first be read over an algebraic closure and descended for a fixed direction by linear solvability. Scalar polynomial combinations along that line preserve the lift.

The proof concerns equations over the line, not an identification of the numerical zero fibre with the special fibre of all polynomial equation kernels. The construction may choose different source representatives for different null directions. Tests on one null line, or independent solves on many null lines, cannot decide the remaining multivariate obstruction. A test across directions must enforce that the **same** momentum-polynomial coefficients realize the normalized target.

## An equivalent finite covariant test

Let \(V\) be one of the three irreducible ordinary generator representations, and let \(S_{\rm m}\) and \(S_{\rm h}\) denote the two finite graded source packets in the table. For either packet, the inverse image of the entire canonical output sector \(J^{-1}(V)\) (with the other sector set to zero) is a finite Lorentz representation. If a single nonzero generator lifts in that packet, its Lorentz orbit spans \(V\) and every generator lifts there. Complete reducibility in characteristic zero then gives an equivariant family of source lifts. Apply this separately to the two packets. Thus the multivariate problem is exactly the linear test in
\[
 \operatorname{Hom}_{\mathrm{Spin}(11)}(V,S_{\rm m})
   \oplus \operatorname{Hom}_{\mathrm{Spin}(11)}(V,S_{\rm h}),
\]
where \(\mathrm{Spin}(11)\) denotes the algebraic spin group after extension of scalars to an algebraic closure. Existence descends by linear solvability.

For a family already proved equivariant, testing its full \(V\)-valued map at a single nonzero null momentum is sufficient. At any transported point the source, target and generator parameter are transported together; equality on the orbit gives polynomial equality on the shell. The input maps into these Hom spaces still have to be constructed exhaustively. A fixed-spin-column substitution or a test only on one generator at the reference momentum is not a substitute for the full family check. The explicit [Maxwell top seed](physical-fk-frozen-null-Maxwell-top-seed-20261119.md) illustrates how an unequivariant seed can pass a row at one null direction and fail it at another.

[Replay receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json). The off-shell gauge obstruction and the decisive 77-column gate are unchanged.
