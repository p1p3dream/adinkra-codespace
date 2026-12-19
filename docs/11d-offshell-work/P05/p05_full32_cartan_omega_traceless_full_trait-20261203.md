# The selected traceless radical class vanishes on the whole pinned trait

**Result.** The gamma-traceless \(128\) projection of \(R_i(\delta)\omega\) is a regular boundary on the full pinned momentum trait, not just on the null fibre. The primitive can be chosen independent of \(\delta\). The gamma-trace \(16\) remains nonzero already on the null fibre. This settles the two projections for the selected \(\omega\); it does not construct a global supersymmetric attachment.

## Low-count route to a full-trait primitive

Use \(t=z+\delta u\) and \(d(\delta)t=\delta^2\omega\) from the [verified attachment input](p05_full32_cartan_changed_vector_complex-20261203.md). In the pinned normal write \(d(\delta)=d_0+\delta D\) and \(R(\delta)=R+\delta M\). Here \(M_i\) is multiplication by the opposite-null bilinear \(h_{ij}\theta_{{\rm rad},j}\), represented by signed contraction in the dual radical-word convention. The active corner is unchanged. The spacetime radical charge anticommutes with \(d(\delta)\).

Write \(P\) for the compact \(128\) projection of the tensor of the radical spinor and the rotation vector. Instead of carrying a primitive through six high-count stages, solve
\[
 d_0c_0=P Rz,\qquad
 d_0c_1+Dc_0=P(Ru+Mz).
\]
The unknowns \(c_0,c_1\) are genuine degree-one Cartan cochains at radical counts one and three. The first equation has 15 columns, exact rank 12, and three kernel directions. All three directions are included in the second equation, together with the 69 new degree-one columns. That augmented-input map has exact rank 60 and admits a solution. The joint spinor-vector orbit-value bases are certified by the exact stabilizer equations and the independent bidegree dimensions \((12,3)\) and \((43,26)\). Projecting the solution to \(128\) preserves both equations.

The two identities imply
\[
 P R(\delta)t-d(\delta)(c_0+\delta c_1)
    =\delta^2(PMu-Dc_1).
\]
Differentiate and use \(d(\delta)P R(\delta)t=-\delta^2 P R(\delta)\omega\). The coefficient cochains are torsion-free over the trait, so \(\delta^2\) cancels in the resulting identity. The constant cochain \(q=Dc_1-PMu\) therefore satisfies
\[
 d(\delta)q=P R(\delta)\omega.
\]
The replay also checks the two literal coefficients independently: \(d_0q=PR\omega\) and \(Dq=PM\omega\) on the dense Cartan orbit. The receipt gives the exact \(c_0,c_1\) coefficients and the evaluation digest of \(q\). This is a positive all-orders identity on the pinned line, not a conclusion from rank stability, finite-order vanishing, or an arbitrary choice of a null primitive.

The trace obstruction [remains nonzero](p05_full32_cartan_omega_radical_trace-20261203.md) without changing the selected attachment. Nothing in this calculation shows that a vector plus a trace spinor suffices for the full algebra or for off-shell supergravity.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_omega_traceless_full_trait.py) and [exact receipt](p05_full32_cartan_omega_traceless_full_trait-20261203.json).
