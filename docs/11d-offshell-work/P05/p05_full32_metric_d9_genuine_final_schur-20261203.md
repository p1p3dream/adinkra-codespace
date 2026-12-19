# Genuine Weyl kernel gain closes the common 52-row panel

**Result.** The final Schur row reads **42653 mod 65521** on the genuine top-kernel generator \(q_0hB_8^{\rm Weyl}\) from highest weight \(40000\), normalized left and right copies \((0,0)\). It gives a **52-row unit minor 50998**, preserving the same 51-row chart. The selected nonzero-source block on \((0,1,2,3,5,6)\) is now entirely included in the common genuine lift. This adds 48 literal signed-transport rows, not a full 104-rank result.

## Direct nonpivot route and cost comparison

After the previous eight row eliminations, the saved ninth gauge has reads \((10797,21773)\), so the final read is \(L=Q_2-3813Q_1\) at the good prime. The audit recovers its ten literal coefficients from the saved elimination, without source information.

On the 178 archived genuine columns, the sealed 42-column top square has unit 8949. For a direct nonpivot \(c\), compute its correction coordinates \(u=M^{-1}T(c)\) from the archived top matrix. The relevant read is \(L(c)-\sum_j u_jL(b_j)\), where \(b_j\) are the top pivots. The direct contractions preserve the archived highest-copy normalizations. Only the pivot reads with nonzero residue \(u_j\) are needed for this screen, even if the corresponding exact \(u\) has more support. Of the 136 nonpivots, 30 have empty correction support and 31 have one-entry support at this prime. The bounded direct batch completed 12 symmetric-traceless and nine two-form nonpivots, caching the basic reads for ten distinct correction pivots. All 21 corrected reads are zero **as residues**. No exclusion follows from them.

The first direct \(22100\) preflight has 24 matching packets and 11 abstract nodes, against 128 and 24 for the untried scalar \(22000\) \(q_0h_+\) alternative. The actual costs are close: 16,276 sparse moves for the first direct column and 16,031 for the scalar alternative, which also reads zero. The nonzero result comes instead from the independently costed Weyl \(40000\) alternative: only the single final Schur covector is contracted, rather than the old multirow gauge batch. It used 7,764,503 counted sparse moves under the unchanged 15-million cap. The previously capped \(22210\) and \(33100\) gauge runs were not restarted.

## Exact common correction

Here \(h=\sum_\alpha\theta^\alpha\partial_{\lambda_\alpha}\) acts on the archived upstairs trace-free Weyl representative. Both \(h\) and \(q_0\) are equivariant, so \(q_0hB_8^{\rm Weyl}\) stays in the allowed Weyl type and bidegree. Its entire top vanishes by \(q_0^2=0\). The read binds both archived highest vectors and their good-prime normalization, and uses the right projection followed by literal exterior transpose.

Subtract the nine exact gauge pivots from this new generator to kill its previously fixed quotient rows. The resulting column still has zero top and reads 42653 at the prime on the last quotient direction. Thus it is nonzero in characteristic zero, and the common determinant is
\[
50786\cdot 42653=50998\pmod {65521}.
\]
Starting from any of the sealed common 51-row solutions, add the unique multiple of this corrected column that enforces the final independent target. The previously certified dependent rows continue to follow from their exact compact identities. This is one common \(B_8\), with no change to \(C_{10}\) or the earlier \(A_6\) choice.

The unresolved sign-live inventory falls to 4,625 orbits and 90,885 literal rows. The target already lies in the 104-dimensional unrestricted compact readout; that membership is not an inclusion in the full genuine image. Neither the source nor the top contractions were replayed.

[Arithmetic receipt](p05_full32_metric_d9_genuine_final_schur-20261203.json) · [Input and cost receipts](p05_full32_metric_d9_genuine_final_schur-20261203-input.tgz) · [Direct screen](../../../scripts/offshell11/p05_full32_metric_d9_nongauge_schur.py) · [Gauge alternative](../../../scripts/offshell11/p05_full32_metric_d9_final_schur_gauge_alt.py) · [Audit](../../../scripts/offshell11/p05_full32_metric_d9_final_schur_audit.py).
