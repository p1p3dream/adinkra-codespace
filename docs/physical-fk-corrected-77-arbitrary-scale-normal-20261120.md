# Arbitrary scale does not repair the corrected frame on a normal thickening

20 November 2026. The corrected 77-column operator test now excludes every nonzero frame map on all smooth mass-shell normal thickenings, with **arbitrary independent regular scale** and without imposing the Einstein equation. It imposes only ordinary scalar-preserving descent and the unchanged full-superfield matter descendant. The earlier calculation had this result with canonical scale, and an arbitrary-scale exclusion on the reduced shell. The new step excludes cancellation by a scale whose reduced part is nonzero and whose first normal variation enters the descendant.

## Frame and scale cannot move beyond two normal layers

Let \(q=p^2\). Work on the pinned one-parameter normal family through a nonzero null momentum, with coefficient ring \(O=k[[q]]\), \(k=\mathbf Q(i)\) or a characteristic-zero extension. The reference PBW basis has sixteen active and sixteen radical labels. Use the same labels across the family. Every anticommutator involving a radical label is divisible by \(q\); this follows from its identically zero reduction.

The [exact ordinary normal factors](physical-fk-corrected-77-ordinary-normal-smith-20261119.md) apply with arbitrary independent scale because its action on the source gauge image is fixed by the transverse metric diagonal. They reduce any candidate frame to a multiple \(cX\) of
\[
X=8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18}.
\]
The other permitted coefficient directions are annihilated by \(q\) and multiply four columns with the literal factor \(q\), so they are zero frame operators. Let \(s\) denote the independent scale PBW column, including any compensator. Define the literal strict three-form potential map
\[
P(c,s)=cA_X+L_A s,
\]
where \(L_A\) is the literal scale-to-three-form readout. This map is injective modulo \(q\). Indeed, if \(P(c,s)=0\) there, both strict matter curls vanish. The frame four-form already vanishes, so the scale has zero four-form. The [rank-144 scale Hessian result](physical-fk-no-scalar-completion-20261119.md) then puts its scale in radical degrees 15 and 16. Its strict Rarita response in the witness row cannot cancel the frame coefficient \(2816/3\) at radical degree 10. Thus \(c=0\). The literal scale \(A_3\) is injective: its curvature kernel lies in top radical degree 16, where the independent potential matrix has exact rank 256 on each minimal active column. Hence \(s=0\) as well.

It follows that \(P\) has a unit maximal minor over \(O\) and remains injective after any central base change over \(O\). Its domain is the frame coefficient and every scale PBW coordinate, not a restricted scale ansatz.

Now impose the unchanged descendant. The [smooth-cone prolongation](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md#the-mass-shell-support-has-no-higher-thickness-near-the-nonzero-cone) gives \(qG_4=qR_\psi=0\) on any coefficient module over the normal line. Call the strict two-curl map on \(A_3\) \(L\). Its positive [normal elementary divisors](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) are all simple \(q\). Therefore \(L(qP(c,s))=0\) implies \(q^2P(c,s)=0\). The unit minor of \(P\) gives
\[
q^2 c=q^2 s=0 .
\]
Thus it suffices to handle modules killed by \(q^2\). This is not a guess about which normal orders can contribute: it follows from the actual strict target. Any such module splits as a \(k[q]/(q^2)\)-module into length-one and length-two blocks, by choosing a basis of \(\operatorname{im}q\), lifts of that basis, and a complement in \(\ker q\). The descendant and extraction commute with that central decomposition.

## The order-one scale spill cannot reach the frame witness

On a length-one block, the known exact-null argument excludes a nonzero frame. On a length-two block write \(c=c_0+qc_1\), \(s=s_0+qs_1\) in the fixed PBW basis. The same argument gives \(c_0=0\). The null descendant, with literal ordinary curls, forces both matter curvatures to be killed by all radical charges. This follows by the verified Rarita Euler implication, the vanishing radical right-hand sides on the 128-dimensional Euler space, and the injective stack of active right-hand sides. These are linear prolongation identities, valid on arbitrary coefficient modules for the null charge algebra. On the regular reduced PBW algebra the common left radical annihilator is degree 16.

The 84 transverse scale four-form rows at the null point each use precisely one active and one radical charge. An isolated scale degree \(d\) contributes to those rows only in degree \(d+1\). Since the output of \(s_0\) is radical-annihilated, these transverse rows vanish on each isolated degree \(d\le14\). The rank-144 Hessian argument then puts \(s_0\) in degrees 15 and 16.

When a fixed PBW word acts on a column of radical degree at least 15, lowering that degree requires consuming an input radical leg by anticommutation. Each such contraction adds a factor of \(q\). Insertion or normal variation of a regular coefficient cannot lower the input degree. Thus the entire first-normal spill of the descendant applied to \(s_0\) has radical degree **at least 14**. The same statement holds for arbitrary sums of left PBW words.

Let \(J\) be the exterior radical ideal in the **reduced** charge algebra. The order-one equation for \(c_1X\) and \(s_1\) now satisfies the original reduced descendant in the quotient by \(J^{14}\), since the spill from \(s_0\) is zero there. This quotient is a coefficient module for the reduced charges; there is no quotient by radical degree in the deformed Clifford algebra. Its common radical annihilator is degree 13. The same null prolongation identities therefore force both order-one curvatures to vanish in all degrees \(\le12\).

Since the frame has zero literal null four-form, this means the transverse scale four-form of every isolated input degree \(d\le11\) of \(s_1\) vanishes. The Hessian result again kills those input grades. The actual scale Rarita witness covector uses at least one radical charge in every word, so the remaining scale contribution is in degrees \(\ge13\). But \(c_1X\) has literal witness \((2816/3)c_1\) at degree 10, which must vanish in the quotient. Hence \(c_1=0\).

This closes the arbitrary-scale normal gap: **no nonzero frame operator survives**. No Einstein condition, chosen conformal scale, or inverse momentum has been used. It does not classify the zero-frame pure-scale solutions of the descendant alone. The full physical operator test eliminates that freedom by its independent Einstein row, as in the previous result.

## Global powers of the mass-shell equation

Lorentz transport gives the result on a normal line through every smooth null point. Suppose the frame and scale coefficients are polynomial modulo \(q^n\). The frame operator reduces to zero on each transported normal line modulo \(q^n\). Its literal coefficients vanish first on the dense reduced null orbit, so they are divisible by \(q\) as polynomials. Divide those identified factors in the polynomial ring and repeat on the same lines to obtain divisibility by \(q^n\). Thus the frame is zero on the full polynomial \(q^n\)-thickening, including its vertex. This does not extend to arbitrary nonuniform momentum-origin quotients, where known origin-supported curvatures remain possible.

The [replay](../scripts/fk/seal_frozen_77_arbitrary_scale_normal.py) authenticates the original normal factors, scale potential rank, both independent Hessian fields, all 84 transverse scale rows and the 228 ordered words of the decisive scale Rarita covector. It checks the filtration bounds and the literal degree-10 witness. [Receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-arbitrary-scale-normal-20261120/sealed.json). The frozen independent matter gauge lift remains absent; this theorem concerns the fixed corrected frame coefficient family.

The [pure-scale continuation](physical-fk-frozen-pure-scale-descendant-normal-20261120.md) now classifies the residual normal kernel: four trace coefficient classes represent zero frame operators, and the only allowed independent scale factors through the scalar source via a top-radical multiplier annihilated by \(q\). Its matter curvature is zero; Einstein also kills the conformal scale. On the full 32-entry scale row the ordinary-descent plus descendant operator has exactly 65,540 simple normal factors and no higher or zero factors.
