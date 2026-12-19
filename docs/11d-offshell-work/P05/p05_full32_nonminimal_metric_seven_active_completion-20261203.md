# A common cubic correction for all 448 seven-active extremal relations

**Result.** The allowed extremal spectator rows do not require a coefficient scan. A second finite doublet completion removes their full possible raw defect for the fixed compact torus and single null rotation. The same corrected \(v'\) satisfies the cubic column, the sixth radical ideal power, the earlier eight-active relations and all 448 seven-active/five-positive-radical words for every spectator. This does not exhaust the mixed annihilator or give simultaneous equivariance for the nine null rotations.

## Exact input sector

Use the pinned \(H_1\) perpendicular to the transverse direction of \(N\), in the [literal mixed weight checker](p05_full32_nonminimal_metric_mixed_weight_rows-20261203.md). All weights below are doubled. Take any seven of the eight independent first-positive active charges and any five of the eight first-positive radicals, with the order fixed. Their product \(a\) is a nonzero PBW word with first weight 12. It is even, since it has twelve odd factors. It acts on \(w=[x]\), \(x=\Phi(\ell^2)\), which has compact weight zero and radical count five. The five radical letters leave count zero. The output before quotienting has weight at most 11 from three lambdas and eight positive active theta coordinates. Thus \(ax=0\) literally for every one of the 448 words; its genuine gauge parameter is zero.

Start from the [sixth-power cubic correction](p05_full32_nonminimal_metric_five_radical_euler-20261203.md) \(v\), with a polynomial representative \(\tilde v\). Choose all its rotation-doublet bases within the compact weight spaces; \(H_1\) commutes with \(N\). Then
\[
 \Delta=\tilde v-\Theta x
\]
is compact-equivariant under this torus as a spectator tensor, has radical theta degree at most five, and has radical count five in an active spectator component and six in a radical spectator component. The \((+1)\)-weight spectator covectors would produce output of weight 13 after \(a\), so they already give zero. For a \((-1)\)-weight spectator the only possible output has weight 11 and no radical theta. Therefore it has three first-positive lambdas and the full eight-positive active theta wedge.

A positive radical charge differentiates a first-negative radical theta coordinate. The five-letter factor therefore sees only terms of \(\Delta\) with exactly five radical theta factors, all first-negative. On the remaining active theta algebra each positive active charge either differentiates a first-negative coordinate or multiplies by one first-positive coordinate. Seven active charges cannot make an eight-positive wedge from a monomial that has no first-positive active theta coordinate. This uses the literal superspace action at null, not just the total weight inequality. Consequently only the following **single input part** of \(\Delta\) can affect any of the 448 rows: exactly five radical theta factors, all first-negative, and at least one already-present first-positive active theta. It is harmless to keep every lambda monomial and both spectator halves of this part.

## Completion of the entire visible input part

Choose the \(N\)-doublets with \(z_h=\mathcal N z_l\), using the coordinate halves for lambda and theta, and the dual halves for the spectator tensor as in the first completion. This normalization can be chosen separately in each \(H_1\) weight. For each monomial in the visible part select a first-positive active theta \(a_h\) and pair it with one of the first-negative radical theta factors \(b_l\). Replace the pair by
\[
 a_h b_l-a_l b_h .
\]
This product is invariant under the even derivation \(\mathcal N\). The second term has exchanged one low negative theta for a low **positive** theta. It is therefore invisible to every product of five positive radical derivatives, even though it still has five radical theta factors. This is the key new pair: a replacement need not strictly lower the radical theta count if it changes the compact sign.

For the other three pairs use the following factors, in the same exterior order:
* On an **active spectator** coefficient, count five means all three lambdas are active and high. Pair them with three more of the five low theta factors. The remaining unpaired lows are the fifth radical theta and the active spectator.
* On a **radical spectator** coefficient, count six means two lambdas are active and high and one is radical and low. Pair the two highs and the high spectator with three more low theta factors. The remaining unpaired lows are the fifth radical theta and the radical lambda.

Every pair uses the same determinant \(a_h b_l-a_l b_h\). In these last three pairs a replacement lowers radical theta degree, since neither the lambda nor the spectator is a theta. All unpaired factors other than the stated two lows are high. Thus each completed polynomial is killed by \(\mathcal N^3\), not merely up to an equation or gauge term. No term has more than five radical theta factors. The original monomial is the only term visible to the five-positive radical derivatives. These identities are valid in the ordered tensor space before taking the symmetric lambda and exterior theta products, so also hold on the actual reduced pure-spinor ring.

Sum these completions with the original coefficients of the selected part of \(\Delta\), to give \(c\), and set
\[
 \tilde v'=\tilde v-c .
\]
The target count, spectator convention and exterior order are preserved. On every seven-active/five-positive-radical word, \(a(\tilde v'-\Theta x)=a(\Delta-c)=0\) identically on the raw polynomials. For the specified allowed weight \((11,3,3,3)\) this also proves that the exposed \(\lambda^3\) coefficient times the unique eight-positive wedge is zero for the corrected representative, without asserting it was zero for the previous representative. No coefficient comparison on the old choice of \(v\) is needed.

## Genuine gauge and the scope of the correction

Since \(ax=0\) raw, this gives the actual quotient relation \(a v'_\alpha=(\partial_\alpha a)w\), with the same signed commutator convention as the [annihilator reduction](p05_full32_nonminimal_metric_annihilator_slice-20261203.md). Degree at most five in radical theta means \(c\) is killed by the sixth radical ideal power, including mixed left multipliers. For eight positive active charges plus five radicals, the corrected difference still has first-weight ceiling 11 after the five derivatives and required first weight at least 12. Thus the earlier eight-active relations are preserved without being rerun. The cubic equation is unchanged since \(\mathcal N^3 c=0\); the one correction works for both spectator halves and all 448 rows.

The proof uses finite polynomial operations on ambient representatives followed by restriction to the same pure-spinor cone, never a truncation of the gauge image or a Gaussian. It does not resolve mixed relations outside the specified first-positive word family, or the equations for all nine null rotations. The checker exercises the determinant expansions in the ordered tensor slots, records the exact cubic zero and verifies that the only surviving degree-five replacement has the wrong compact sign for the five derivatives.

[Exact tensor controls](p05_full32_nonminimal_metric_seven_active_completion-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_nonminimal_metric_seven_active_completion.py).
