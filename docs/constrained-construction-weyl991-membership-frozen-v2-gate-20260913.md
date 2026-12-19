# Frozen Weyl1144 image gate for the saved mixed991 witness

September 13, 2026. Necessary-condition diagnostic only.

Inputs are the pinned physical Clifford basis, the full integer Weyl projector
P540 on 55 by 55 ordered pair tensors, and the saved mixed991 witness
3v=3(e17+e288), r=600 Echi,q m_q(3v), at q=e0 and timelike p=e0.
The preceding kernel-D gate certified Dchi,q r=0 on all 165 A3 components,
separately from the ordinary-spinor contribution. It did not certify image
membership or a factorization of the full kernel-b residual.

Test r in image A, where A=E_W(q) P540 and
E_W(q)(W)_ab=sum_(i<j) W_ab|ij Gamma^ij q.
W is an algebraic Weyl tensor: pair symmetries, first Bianchi, and zero Ricci.
Gamma trace of E_W vanishes by Bianchi and Ricci. Symmetrizing the two
charges in Dchi E_W kills the C Gamma3 term; its remaining C Gamma1
coefficient is the first Bianchi identity. Thus this is a covariant strict
zero-old-l auxiliary injection, not just a pointwise kernel vector.

Optimize by Clifford signed-permutation labels only after verifying every
one of the 1760*3025 matrix entries has the proposed block support.
Row label is the output spin of Gamma_ab acting on that row's spin.
Column label is the output spin of Gamma_ab Gamma_cd acting on e0.
The projector must preserve these labels on every nonzero entry as well.
Each row block has 55 coordinates. All arithmetic is device integer arithmetic.

A positive result requires a rational preimage reconstructed and verified on
EVERY original integer equation, plus a Weyl tensor W=P540 x satisfying
P540 W=540 W and an independent direct contraction E_W W=r.
Per-block denominators are permitted and exported. No modular rank equality
alone is a positive result. A negative result requires an exact rational
left separating functional and an independently verified nonzero augmented
minor, both exported. Reconstruction/overflow/support failures fail closed.

Also test the explicit local degree-one candidate
mW(q,psi)=P540[bar(q) Gamma_ab (p_c psi_d-p_d psi_c)]
on the same input. Export its complete output and test exact proportionality
to r. This is a single specified curl map, not a claim that all degree-one
maps were classified by this producer. No claim of full mixed closure,
source embedding, or irreducibility follows from this witness gate.

A positive witness is followed, separately, by the full kernel-b residual
factorization and a covariant degree-one map test. Do not add another
representation before this gate settles. Run normal, memcheck, synccheck,
and deterministic replay under the shared GPU lock; retain all failures.

## Version 2 synchronization correction

The first version passed its normal and memory checks but failed synccheck
in the modular block solver. Preserve that failed family. Each thread now
copies the shared pivot decision locally, then all threads synchronize before
any thread can start the next pivot search. This prevents the next iteration
from replacing the shared decision while other warps still test it. The
mathematical operator, inputs and certificate acceptance rules are unchanged.
