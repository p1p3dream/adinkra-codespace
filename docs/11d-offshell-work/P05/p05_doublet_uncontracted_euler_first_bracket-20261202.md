# P05: uncontracted form Euler control fails its first dual-auxiliary square

Restore the 32 ordinary form inputs of the [metric-only relaxation](p05_doublet_form_only_common_gram-20261202.md) using an uncontracted charge-times-Euler carrier. This is a bounded algebraic control. The polynomial reciprocal, all 36 leading even mixed brackets, and all 36 leading old odd equations pass together. The next Ward-linked odd block fails for the specified slotwise returns.

## Raw reciprocal and quotient construction

On the five-dimensional untilted slice use the literal paired form Hessian \(K_{C,+}(p)\) from the raw signed form space to the opposite signed dual. The opposite symbol is \(K_{C,-}(p)=K_{C,+}(p)^{\mathsf T}\). The active auxiliary row is
\[
 E_{j,\pm}(p)=e_j\otimes K_{C,\pm}(p)
\]
on form inputs and zero on the metric. The independent dual auxiliary has zero ordinary forward row. Both slots have 352 raw coordinates per sign, from eight charges times 44 raw form coordinates; these are not physical mode counts. The constant inter-sign odd pairing in the active, dual order is \(J_Y=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)\). Its Ward reciprocal into old bosons is zero on the active slot and minus charge-\(j\) block extraction into old forms on the dual slot. The checker evaluates all 240 paired reciprocal coefficients on the raw gauge complex. Input gauge is annihilated by the old Euler symbol, and the output return needs no inverse momentum.

At \(p=e_0\), the 32 form coordinates in the actual old quotient have Euler image \(A\) of rank 32 in the raw 44-dimensional target. Choose a constant left inverse \(L\) on this image by its exact pivot rows. It is not an inverse as a function of \(p\). With \(F_j^U\) the old arrows restricted to form inputs and \(D_i\) from the complete relaxed tuples, choose
\[
 P_i=[-D_iF_0^U L\mid \cdots\mid -D_iF_7^U L].
\]
Then all 64 ordered factorizations \(P_i E_j|_U=-D_iF_j^U\) hold. On metric inputs the earlier tuple equations supply the mixed brackets. Thus all 36 mixed equations hold on the whole 44-coordinate input for these returns.

The saved common Gram is used without a new search. Take its Hermitian average \(G\), then the nondegenerate even pairing \(H=\left(\begin{smallmatrix}G&I\\I&0\end{smallmatrix}\right)\) with inverse \(\left(\begin{smallmatrix}0&I\\I&-G\end{smallmatrix}\right)\). Put \(D_i\) and \(P_i\) in the first factor. In the unchanged old kinetic normalization \(1/2,1,-2\) for metric, form and fermion relative to the archived paired rows, the leading Ward return from the auxiliary bosons to old fermions is \(C_i^+=-K_F^{-1}(D_i^-)^{\mathsf T}H\) with \(K_F\) taken at \(e_0\). All 36 leading old odd identities are checked on this same pairing.

## First failed block and its scope

Write \(Z^\lambda_i\) for the degree-zero variation of the dual odd slot from auxiliary bosons. The opposite-sign Ward identity with \(J_Y\) fixes \(Z^\lambda_{i,+}=(P_i^-)^{\mathsf T}H\). Since the ordinary bosons have no row into the dual slot, the leading old-fermion-to-dual coefficient in the anticommutator is
\[
 (P_i^-)^{\mathsf T}H D_j^++(P_j^-)^{\mathsf T}H D_i^+ .
\]
For a square, divide this by two. Contract that coefficient on the left with the actual opposite Euler image \((E_k^-|_U)^{\mathsf T}\). The slotwise prescription and the fixed old odd repair then force
\[
 (E_k^-|_U)^{\mathsf T}(P_i^-)^{\mathsf T}H D_i^+
   =(F_k^{U,-})^{\mathsf T}K_F(4I-F_iB_i).
\]
The right side is independent of the choice of common Gram or the extension of \(P_i\) off the Euler image, once the slotwise prescription is fixed.

The exact witness is charge \(i=0\), detector charge \(k=1\), form column 0 and old-fermion input column 5 in the pinned zero-based quotient. The contracted value is \(-8\) for the square, or \(-16\) for the anticommutator. The form detector is the conjugate of \(e_1\wedge e_2\wedge(e_5+i e_6)\); the old input is supported in vector-spinor slot 1 with spinor entries \((21,-1),(22,i),(24,-i),(27,1)\). This rules out the **specified ordered factorization**, not the whole carrier.

Indeed, the mixed equations only fix the symmetric part of the slotwise returns. An antisymmetric change can add \(D_iF_k^U\) to \(P_iE_k|_U\) and subtract it from \(P_kE_i|_U\), leaving their mixed sum and the old odd repair unchanged. The checker verifies that this clears the chosen contracted block. It does not show that all old-fermion-to-dual equations can be cleared simultaneously. No arbitrary-\(P\) fit, further bracket test, finite-tilt lift, or auxiliary roster inference is made.

[Checker](../../../scripts/offshell11/p05_doublet_uncontracted_euler_first_bracket.py) and [exact receipt](p05_doublet_uncontracted_euler_first_bracket-20261202.json). Receipt SHA-256: d4bf7349ad8db6b132089a154607d9976fb2cb498c98e3e9dd5d622e55b53120 (byte-identical local replay).
