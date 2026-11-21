# A globally split completion of the ordinary curvature target

19 November 2026. This is a changed-source comparison construction. It keeps the literal extraction on the old \(H_{320}\oplus\Psi\) summand and the literal ordinary gauge-for-gauge tower, but replaces the unchanged descendant by one with the full derived correction. It is not the frozen off-shell solution or an irreducibility theorem.

## Exact minimum for a global regular target

Let \(\mathcal A\) be the regular ordered PBW operator algebra over the polynomial momentum ring, or over the exact mass-shell ring \(S/(p^2)\). The independent ordinary potential module is
\[
P=\mathcal A\otimes\bigl(\operatorname{Sym}^2 V^*\oplus\Lambda^3 V^*
                       \oplus(V^*\otimes\Sigma)\bigr)
\]
with \(66+165+352=583\) coordinate types. Its [global ordinary curvature quotient](physical-fk-ordinary-component-curvature-quotient-20261119.md) is \(P/\operatorname{im} K_{\rm comp}\), with each gauge arrow having a factor of \(p\).

Require a finite free source extension preserving the old extraction, and require actual surjectivity onto this quotient as a regular polynomial operator module, not merely full rank at generic nonnull momentum. Reduce any surjection by the PBW augmentation \(\mathfrak a=(p,D)\). The gauge image contributes nothing at this grade, so the reduced target has dimension 583. The old source contributes exactly one dimension there, the metric scale \(h=-2g\Psi\). The typed frame metric has positive derivative weight; the literal old \(A_3\) and \(\psi\) have no algebraic head. A free supplement of size \(d\) contributes at most \(d\) after augmentation. Therefore
\[
\boxed{d\ge 582.}
\]
The bound also holds over the full exact mass shell. The earlier **362** generic capacity count used only dimensions. The [sharp generic continuation](physical-fk-frozen-generic-ordinary-tower-minimum-20261120.md) raises it to **550** by exact little-group characters, and to **582** when the exact polynomial gauge lifts and unmodified form tower are required. The **197** minimum is for the ordinary gauge lift alone with that original tower, not for surjectivity onto all curvatures.

## Attaining source and exact component quotient

Add the even symmetric traceless \(S_{ab}\), the even independent \(U_3\), and the odd independent vector-spinor \(\Xi\), of dimensions **65, 165, 352**. Define
\[
h'=h+S,\qquad A'_3=A_3+U_3,\qquad \psi'=\psi+\Xi .
\]
There is a regular equivariant section of the **potential readout** \(L'\): set the old \(H\) to zero, choose \(\Psi=-\operatorname{tr}_g(h')/22\), and supply the traceless metric residual with \(S\). Subtract the actual old matter outputs from the requested \(A'_3,\psi'\) and use the two independent matter fields for the differences. This section neither divides by momentum nor chooses representatives of the gauge quotient. In particular it does not contradict the lack of a global regular gauge projector on \(P/\operatorname{im}K_{\rm comp}\).

Keep the original vector gauge lift, with zero value in all new blocks. The form and spinor columns send \(B\mapsto p\wedge B\) into \(U_3\) and \(\epsilon\mapsto p\epsilon\) into \(\Xi\). Thus \(L'K'=K_{\rm comp}\) and both form gauge-for-gauge compositions vanish as source operators. The exact target curvature kernel gives
\[
\ker F'_{\rm ord}=\ker L'\oplus\operatorname{im}K',
\qquad
M'/(\ker L'\oplus\operatorname{im}K')\simeq P/\operatorname{im}K_{\rm comp}.
\]
Directness follows because parameters in the kernel of the ordinary target arrow are precisely the exact form parameters, on which the source arrow is also zero. The potential-invisible shifts are a separate free graph of rank 320: if \(s\) is the section above and \(i_H\) the old frame inclusion, the graph generator is \(i_H-sL'i_H\). The old \(H\) projection is its inverse onto \(\ker L'\).

The ordinary quotient of this changed source therefore has the complete independent target, globally, including its scheme-theoretic mass-shell version. Imposing the ordinary Euler equations after that base change gives the same independent \(44+84\mid128\) smooth-null quotient, without using an inverse null momentum invariant. Additional physical supersymmetry relations must still be imposed and checked separately.

### Full source gauge resolution

Include the 320-column invisible graph \(Z_H=i_H-sL'i_H\) as a separate generator alongside the literal 98-parameter arrow. The map \((\pi_H,L')\) is an explicit polynomial isomorphism \(M'\to H\oplus P\), with inverse \((x,y)\mapsto Z_Hx+sy\). In these variables the full source gauge variation of \((u,g)\) is \((u+\pi_HK'g,K_{\rm comp}g)\). The triangular parameter change \(\widetilde u=u+\pi_HK'g\) splits the complex into the ordinary target complex and a contractible identity pair on \(H\). It leaves the form parameter tower unchanged because \(K'd_1=0\).

The splitting involves no momentum inversion. It survives every central base change and adds no homology to that of the independent ordinary target. This statement does not claim that ordinary curvature exactness itself survives nonflat base changes. Over the polynomial ring and the full exact mass shell, where target exactness is already proved, the 418 source gauge columns exhaust the curvature kernel and have no parameter relations beyond the two original form stages.

## Descendant and native replay

Use the total gauge-invariant correction
\[
\Delta=p\wedge\left(C^{-1}D A'_3+\tfrac14W^2\psi'\right).
\]
It gives the corrected descendant \(C^{-1}D G'_4=-W^2R'_\psi/4+\Delta\), identically. This extends the ordinary output by its determined graph and preserves the exact gauge kernel. The [forced-symbol result](physical-fk-literal-tower-auxiliary-symbols-20261119.md) explains why keeping only two primitive terms would not work with this literal parameter tower. Here \(\Delta\) is derived, not a new independent auxiliary multiplet. The construction does not establish finite component supersymmetry closure, an auxiliary action, or positive \(F,K\) with the unchanged descendant.

The executable profile *adynkra-11d-global-ordinary-column PLAN F|K|L|S|Z ORDINAL [out.ndjson]* emits the regular ordered PBW columns with the sealed old plan. The new source indices are 321 through 385 for the metric, 386 through 550 for the three-form and 551 through 902 for the vector-spinor. The K command retains exactly the 98 ordinary parameter columns; Z emits the separate 320 potential-invisible graph columns; S emits the 583 columns of the potential section. The F command emits one *auxiliary_total* block rather than separately claimed invariant curls of the Clifford bands.

The [native exact replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/global-ordinary-native-exact-appends.json) verifies all 582 new columns. It reconstructs the total auxiliary identity from the emitted curvature rather than from the potential, compares the old scale column against the old primitive correction, and checks all 847 appended matter gauge coefficients and both form gauge-for-gauge compositions. The output blocks contain 12,945 Riemann, 1,320 four-form, 3,520 Rarita and 168,960 total correction coefficients in the new columns. The nominal dimensions are 903 source and 98 ordinary gauge parameter components.

The [section and graph receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/global-ordinary-native-section-and-graph.json) verifies all 583 section basis columns against the implemented readouts, including 130,504 ordered coefficients. It checks the actual graph columns at the two ends of the old frame basis, with 167,901 and 430,998 coefficients, and a traceful derivative-valued metric that exercises noncommuting PBW composition. The all-320 exact claim is the section identity \(L'(i_H-sL'i_H)=0\), not an assertion that all 320 large graph columns were separately numerically replayed.
