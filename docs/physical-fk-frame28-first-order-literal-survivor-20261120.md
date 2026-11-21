# The literal high-frame source passes the first null momentum order

20 November 2026. There is a **parity-preserving source in the original typed frame and independent scale**, over
\[
p=t(e^0+e^1),\qquad t^2=0,
\]
with nonzero ordinary matter curvature and both actual uncurled gravity identities. This is a characteristic-zero existence result with an exact finite rank certificate. It is not a second-order lift, a polynomial off-shell \(F\), or the independent frozen \(K\). The combined rational \(S_1\) can be recovered by the indicated right inverses, but an expanded representative has not been archived.

## Select the first-order sources in the correct boost block

The [explicit literal head](physical-fk-frame28-literal-first-lift-20261120.md) has a pure \(W^2\) gravitino descendant at order zero and satisfies both zeroth-order uncurled identities. Project its two frame packets to the weight-\(+1\) null boost eigenspace. The PBW **coefficient** basis is dual to the raw charge-index basis, so its active and radical weights in this projection are \(-1,+1\), respectively. The Clifford spinor factor and the upper vector factor of the typed raw frame are transported separately. The two projected heads have 487 and 24 terms. Independent literal replays show the full transported three-form derivative and metric derivative are unchanged; the leading \(h_{29}\) is still exactly zero.

The exact first-order correction tuples now have only three nonzero entries as blocks: imaginary \(h_{27}\) with 686 coefficient cells, real \(h_{29}\) with 729, and real \(v_{30}\) with 1,080. All are weight \(+3\). The coupled \(h_{27},v_{30}\) pair is in signed Clifford XOR sector 16. Their coupled inverse problem is over the actual first-order gradients: the quotient removes the \(n\)-line from a vector coefficient, and removes \(n\odot\xi\) from the symmetric metric coefficient.

At \(v_{30}\) the two PBW holes have radical count \(r=0,1,2\), and their complementary PBW word contributes weight \(2-2r\). To have total weight 3, a vector-spinor coefficient would need weight \(1+2r\). For \(r=1\) the external weight \(+3\) can only be the \(n\)-line tensored with a weight-\(+1\) spinor and is killed by the actual gradient quotient. For \(r=2\) there is no external weight \(+5\). For \(r=0\), only weight-\(+1\) transverse spinors remain after quotienting the \(n\)-line. XOR sector 16 chooses one spinor at each transverse axis for each active two-hole mask. Thus the entire required \(v_{30}\) quotient has exactly \(9\binom{16}{2}=1,080\) rows. This upper bound holds for **all** corrections in the specified sector, not just the sample.

## The metric-zero source actually fills all 1,080 gravitino coordinates

The source packet generator takes degree-26 frame coefficients on six-hole masks, uses the actual gamma-tracefree typed frame and the boost projector, and computes the exact metric-to-null-quotient matrix. Rational nullspace relations in those matrices produce 2,304 integral source directions. Every metric cancellation is checked against its literal rows. No assumption of a freely adjustable \(v_{30}\) is used.

The CUDA generator assembles the needed **literal** quartic response: the exterior-cubic strict \(A_3\) coefficient, the outer charge, its \(C^{-1}\) transport, and the full gravitino projector with its two different Clifford normalization factors. It evaluates 7,014 four-label masks and 57,501 requested raw frame slots, retaining only the used responses. It never uploads or allocates a dense full \(H_{26}\) matrix. The symbol kernel took about 39 ms on the 4090. An independent slot-first CPU replay uses successive right-to-left PBW insertions and matches all **632,511** integer output cells. Exact recombination gives 1,749 nonzero columns on the 1,080 rows after actual gradient projection.

The exact GPU eliminator gives rank **1,080/1,080** at both 257 and 509, with or without the appended physical right-hand side. An independent replay reads the original signed integer coefficients of the selected 1,080-column minor and finds determinant **6 modulo 257**. This proves full row rank in characteristic zero. It is not an inference from agreement in two finite fields alone. Moreover, every source column in this rank proof already has zero projected metric. This is the needed simultaneous statement.

## Complete the first-order coupled lift

The independent literal metric map on degree 26 plus degree-27 scale is surjective by the [compact metric adjoint proof](physical-fk-frame28-literal-first-lift-20261120.md). This remains true on the required boost and XOR block, because the map and the fixed null gauge quotients preserve the two gradings. The literal Clifford-source shift identities are verified on all 44,550 cubic entries and on the whole scalar two-charge stencil.

First choose a metric preimage for the imaginary \(h_{27}\) correction. Its undesired \(v_{30}\) lies in the same proved 1,080-dimensional range, so it can be canceled by a metric-zero \(H_{26}\) correction. Choose another metric-zero combination to realize the required real \(v_{30}\). This solves both components of the simultaneous \(h_{27},v_{30}\) constraint.

The independent degree-29 metric correction is then supplied by the order-one \(H_{28}\) and scale. Any new \(v_{32}\) from that correction is absorbed in the forward metric law by \(H_{30}\) and scale via the independently surjective degree-31 metric symbol. The reverse derivative of a degree-32 correction is zero at this order. These operations realize the exact correction classes computed by exterior reinsertion modulo actual gradients, so both full uncurled equations hold through order one.

Because the correction is multiplied by \(t\), it does not change the nonzero first-order curls of the head. Those curls already obey the unchanged matter descendant and ordinary Euler on this null jet. The construction uses no extra auxiliary field. Transport under the stabilizing Spin(9), which preserves the source, equations, and actual gauge images, spans the irreducible 128-dimensional first-order null Rarita curvature space starting from this nonzero direction.

The next test is the first genuinely new coefficient beyond this result, at order \(t^2\), not a repeat of the independent first-order target test. The result is compatible with the fixed 77 parity obstruction because it uses higher exterior frame degrees and a nonflat rank-one null jet.

[Packet staging](../scripts/fk/stage_h26_coupled_symbol_probe.py), [CUDA symbol kernel](../cuda/fk_h26_clifford_quartic.cu), [independent exact replay](../scripts/fk/fk_h26_clifford_quartic_reference.cpp), and [characteristic-zero rank seal](../results/fk_eq40_20261031/physical-fk-frame28-literal-first-lift-20261120/literal-first-order-existence-sealed.json).
