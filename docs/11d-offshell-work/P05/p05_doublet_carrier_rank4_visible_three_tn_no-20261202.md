# P05: At total rank four and visible rank three, the two original graphs cannot both vanish

For the fixed \(c=0\) returns, **total rank four with visible rank three and \((s_L,s_R)=(0,0)\) is excluded**, even with the allowed rank-one invisible Schur remainder. In particular, both invisible pairs cannot see a nonzero remainder. Exactly one pair must be active, and its opposite side must have positive original mismatch rank. This is a new rank-four restriction, not a replay of the rank-three double-zero argument.

With both original graph maps zero, the visible factor lies in \(TN\). At least one invisible pair sees the rank-one remainder \(R_{\rm pair}\). Eliminate its rank-three probe-bottom contribution \(-I_3\otimes R_{\rm pair}/2\). The rank budget forces the mismatch into the kernel of that extra bottom block to vanish. Let \(k\) be a nonzero two-entry vector in \(\ker R_{\rm pair}\). Each of the three two-column probe groups can be projected along \(k\), and all projected graph residuals must be zero.

On \(TN\), the middle group has residual \(Q T_m+iZ/2\) with \(Q=P^\dagger\), so its projection forces \((Z-Z_0)k=0\), where \(Z_0=2iQ T_m\). The literal invisible coefficients in the remaining two groups act by scalars on each pair. Thus using \(Z\) or \(Z_0\) makes no difference on those projected columns. Their two outer-channel residuals require
\[
 Q[A\, \operatorname{diag}(k,k),\ B\, \operatorname{diag}(k,k)]=0
\]
for the pinned \(6\times4\) maps \(A,B\) over \(TN\).

The displayed six-by-four matrix has **rank four for every complex projective \(k\)**, on either tensor side. The checker certifies a Bézout identity for selected maximal minors at \(k=(1,x)^T\) and supplies a nonzero maximal minor at \(k=(0,1)^T\). Its image cannot fit the three-dimensional kernel of the rank-three \(Q\). This contradiction uses the active remainder rather than assuming it is absent.

If both pairs were active, each would force its original mismatch to vanish, returning to the excluded case. The remaining visible-rank-three total-rank-four case is therefore one active pair with original mismatch zero and an inactive partner of original rank one or two. No claim is made for visible ranks two or four.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_visible_three_tn_no.py) · [Receipt and projective minors](p05_doublet_carrier_rank4_visible_three_tn_no-20261202.json).
