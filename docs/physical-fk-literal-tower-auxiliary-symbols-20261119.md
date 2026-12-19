# The literal gauge tower forces all four auxiliary Clifford bands

19 November 2026. The [source-tower obstruction](physical-fk-frozen-gauge-tower-minimum-20261119.md#the-unchanged-descendant-is-incompatible-with-the-source-tower) rules out the unchanged descendant on a regular free source that lifts the literal ordinary parameter tower. This note determines what an auxiliary correction must supply. It also explains why the positive two-primitive-band construction needs a different source parameter presentation.

## The leading correction is fixed, not an ansatz

Write \(e=p\wedge\). Keep the ordinary independent shifts of \(h,A_3,\psi\) and require \(K_B(e\lambda)=0\) on the source itself. For a regular free PBW source, the dual Koszul argument gives
\[
K_B=Je,\qquad L_AJ=I+U_Ae,\qquad L_\psi J=U_\psi e.
\]
These are exact operator identities over both the polynomial momentum ring and the exact mass shell. Let the corrected descendant be
\[
C^{-1}DG_4=-\tfrac14W^2R_\psi+\Delta,\qquad e\Delta=0.
\]
Every ordinary closed polynomial \(\Delta\) in this degree is \(e\mathcal U\) for a regular spinor three-form readout \(\mathcal U\), by the exterior Koszul complex. Its possible homology over the mass-shell quotient is only in the two top form degrees, not degree four.

Compose with \(J\) and take the first momentum grade. The four-form contributes \(eC^{-1}D\), while the Rarita curvature has at least two momenta. Therefore
\[
e\,(\mathcal U J-C^{-1}D)=0 \pmod{\mathfrak m^2}.
\]
On momentum degree zero, the stacked map \(X\mapsto(e^a\wedge X)_{a=0}^{10}\) is injective on spinor three-forms. Its integer Gram matrix is \(8I\): each basis form survives wedging with the eight axes it does not contain. Hence
\[
\boxed{\ \mathcal U J\equiv C^{-1}D\,I_{\Lambda^3}\pmod{\mathfrak m}\ }.
\]
This is a literal first-derivative symbol, with all 32 derivative labels and all 165 source form labels. No covariant projector, scale choice, or higher derivative terms can change it. It is independent of the polynomial representative of \(\mathcal U\), since two exterior potentials for \(\Delta\) differ by \(e\)-exact terms.

The formal input coefficients span the entire spinor three-form, of dimension 5,280. In the Clifford decomposition
\[
 \ker T\big|_{\Lambda^3}
 \ \oplus\ W\ker T\big|_{\Lambda^2}
 \ \oplus\ W^2\ker T\big|_{\Lambda^1}
 \ \oplus\ W^3\Sigma
\]
the forced dimensions are **3,520, 1,408, 320 and 32**. Both nonprimitive bands are compulsory. In particular, keeping the literal source tower while adding only the two primitive bands, or the two primitive bands plus a spinor trace, cannot satisfy the corrected full-superfield identity. A fixed nonzero momentum chart can have additional quotient relations and does not test this first-grade polynomial condition. These counts are dimensions of the forced formal symbol, not a count of independent new fields.

## Only the summed curvature is gauge invariant

On \(K_B=Je\), the first momentum grade of the correction potential variation is fixed to \(C^{-1}D e\). The unprojected curl vanishes by \(e^2=0\). Let \(P_j\) be the four constant projectors onto the bands above. The corresponding lowest-grade variation of a weighted curl of the split bands is proportional to
\[
e\left(\sum_{j=0}^3 c_j P_j\right)e.
\]
At \(p=e^0\) and independently at \(p=e^0+e^1\), the exact coefficient matrices have rank three as functions of the four weights, with kernel \((1,1,1,1)\). In particular no single band's curl, and no proper sum of the four projected curls, is separately invariant with these literal readouts. The equal-weight cancellation is exact for arbitrary momentum by \(\sum_j P_j=I\) and \(e^2=0\). Momentum-higher corrections cannot cancel a nonzero coefficient at this grade. The same null test applies to the mass-shell base.

The [exact replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/literal-tower-auxiliary-symbols.json) derives the four spectral projectors from the pinned Clifford wedge and trace in 32 integer sectors. It verifies the four multiplicities, the stacked wedge Gram matrix, and independent rank-three witness rows in both charts. These chart witnesses constrain the polynomial symbol; they are not a complete analysis of a localized gauge theory.

## A regular comparison target for the changed construction

For any \(A_3,\psi\) realizing the literal ordinary gauge arrows, one can set
\[
\mathcal U=C^{-1}D A_3+\tfrac14W^2\psi,\qquad \Delta=e\mathcal U .
\]
Its variations under \(B,\epsilon\) are \(eC^{-1}DB\) and \(\tfrac14eW^2\epsilon\). Thus \(\mathcal U\) gives a class in the spinor three-form quotient modulo actual \(e\)-exact shifts; its single total curl is unambiguously gauge invariant. This is a derived comparison target, not an independent auxiliary multiplet or off-shell closure proof.

The [two-primitive-band construction](physical-fk-trace-compensated-primitive-source-20261119.md#reducibility-and-the-full-superfield-quotient) adds a one-form source gauge parameter and uses a chain projection to the ordinary tower. It need not satisfy the literal composition \(K_B(e\lambda)=0\) with that extra parameter held zero, so it is not contradicted by this test. Dropping the extra parameter without changing the construction does not restore the literal tower. The choice is between a different source parameter presentation and a correction carrying the full symbol above. Neither is a positive solution of the unchanged frozen six-item problem.
