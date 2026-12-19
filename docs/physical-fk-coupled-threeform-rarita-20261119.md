# Joined local three-form and gravitino gauge lifts

19 November 2026. This enlarges the [dual-typed H and scale source](physical-fk-dual-local-gauge-and-susy-boundary-20261119.md). It is not a promotion of the frozen source or a completed physical quotient.

## The three-form arrow must couple to the gravitino

The [earlier 352 source](physical-fk-alternate-a3-gauge-source-20261119.md) lifts the ordinary three-form gauge in isolation. Let \(W\) be Clifford wedge, \(T\) Clifford trace, and \(P_0,P_1,P_2\) the degree-two projectors of dimensions \(1408,320,32\). The weights needed to couple a three-form potential to the fixed gravitino split differ from the weights of that isolated lift.

Use an independent odd source \(U\) in \(P_0+P_1\), with the earlier one-derivative formula for \(A_U\). Set
\[
  K_U B=(\tfrac{25}{28}P_0+\tfrac{11}{8}P_1)C^{-1}DB,
  \qquad Z(U)=(\tfrac{28}{25}P_0+\tfrac8{11}P_1)U .
\]
There are 55 exact checks of \(\delta_B A_U=p\wedge B\). Split the fundamental-spinor three-form \(C^{-1}D A_U-p\wedge Z(U)\) into \(-W^2\psi_U/4+U_3+WU_2\). The compensator removes the first two bands of \(C^{-1}DB\); the remaining band is \(W^2\chi_B\), where \(\chi_B=T^2P_2 C^{-1}DB/220\). Since \(W^2\) commutes with ordinary momentum wedge, this gives \(\delta_B\psi_U=-4p\chi_B\) and zero variation of the primitive auxiliary potentials. The two discarded alternatives have actual nonzero gravitino curl witnesses on \(P_0\) and \(P_1\). In particular, the 352 source cannot fill the absent \(P_0\) through an algebraic Lorentz-equivariant \(Z\) in this split.

## The undressed gravitino arrow and its triangular join

Take an independent even \(Y^\beta{}_c\) in \(\operatorname{End}(S)\), dimension 1,024. Define
\[
  \psi_{Y,a}^{\beta}=\tfrac{i}{16}(\Gamma_a C)^{dc}D_dY^\beta{}_c,
  \qquad (K_Y\epsilon)^\beta{}_c=D_c\epsilon^\beta.
\]
The symmetric gamma bilinear selects the Clifford bracket, and the exact product gives \(\delta_\epsilon\psi_Y=p\epsilon\) on all 32 columns. In the multiplicity-one Lorentz form decomposition of \(\operatorname{End}(S)\), a rank-six affine solve forces all six projected weights to be one. No proper subcollection suffices for these fixed one-derivative maps.

For the combined potential \(\psi=\psi_{H,\Psi}+\psi_U+\psi_Y\), replace the isolated \(B\) lift with \((K_U B,4K_Y\chi_B)\). The original metric vector lift does not touch the new sources. The four-form and gravitino arrows now lift independently: the \(B\) lift gives \(p\wedge B\) on the three-form and zero on the *potential* \(\psi\), not merely its curl. All 19,360 independent \((B,D,p)\) coefficient inputs cancel and changing the compensation sign fails in every one. The \(\epsilon\) lift is the undressed target gradient. The target curvature and Euler maps annihilate the standard gauge arrows exactly in all three sectors. This does not test joint off-shell supersymmetry closure or establish exactness of a source gauge-for-gauge complex.

## Why the unchanged descendant still fails

For \(U\) alone, a nonzero \(pD^2\) curl and a nonzero primitive four-form descendant quotient were both found. Thus this independent \(U\) requires auxiliary descendant terms, even though its gauge arrow is exact. Furthermore, adding \(Y\) introduces an independent *physical-image* term. Restricted to the new summands, after outer momentum wedge the form is
\[
  C^{-1}D G_{4,U} =
  -\tfrac14 W^2(p\wedge(\psi_U+\psi_Y))
    +p\wedge\left(U_3+WU_2+\tfrac14 W^2\psi_Y\right)
    .
\]
The displayed \(Y\) image term is gauge-invariant after the outer wedge, but it is not a primitive correction and does not preserve the pinned physical descendant.

Within these fixed local, nonnegative-weight extraction maps, that term cannot be repaired by assigning \(A_3\) a contribution from \(Y\). Give \(D\) weight one and \(p\) weight two. The nonzero \(Y\) image starts at weight three, so only algebraic \(A_3(Y)\) can contribute to its cancellation. There is one Lorentz map, the rank-three Clifford projection, and it gives a nonzero \(pD\epsilon\) coefficient under the forced \(Y\) lift. No other fixed source block can cancel it at that grade: the odd \(1728\) has no algebraic spinor map from \(\epsilon\), and the even metric and scale extraction operators already start too high. Thus the rank-three projection must vanish to preserve ordinary three-form curvature under \(\epsilon\). Setting it to zero leaves a nonzero \(Y\) descendant coefficient. This obstruction does not cover changing the potential maps, introducing other representations, or changing the descendant.

## Exact receipts

The [exact triangular join](../results/fk_eq40_20261031/physical-dual-typed-coupled-forms-20261119/triangular-gauge-and-descendant-boundary-v2.json) records the coefficient checks and the two independent \(Y\) witnesses. The [coupling, rank-six spinor lift, and primitive descendant witnesses](../results/fk_eq40_20261031/physical-dual-typed-coupled-forms-20261119/) retain their distinct operator scope. Neither these results nor the running fixed-family rank calculation certify the original six-item physical F/K checklist.

The [trace-compensator follow-up](physical-fk-trace-compensated-primitive-source-20261119.md) changes the extraction and removes the need for the independent \(Y\) sector. It gives both ordinary gauge arrows with a purely primitive auxiliary correction.
