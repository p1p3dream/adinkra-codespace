# P05: Independent verification of the one-sided saturation exclusion

Both orientations of the [partner-line proof](six-rank-three-partner-line-20261202.md) check exactly. This closes \((2,0),(0,2),(2,1),(1,2)\) at rank three for the fixed \(c=0\) returns. Together with the joint \((2,2)\) obstruction, any remaining rank-three factor must have both mismatch ranks at most one.

The checker rebuilds both actual cross maps from the sealed transfer and verifies the normalized channel slots. The outer projection of any row in the saturated pencil that kills the shared middle readout is uniquely \(cE\), with \(E\) the four-row outer basis. The assignment \(u\mapsto c\) on these rows is injective: if the outer projection and middle readout vanish, the saturated equation makes the entire row vanish. The partner's exact outer map \(B=E\Delta_{\mathrm{partner,outer}}\) is invertible in both orientations.

* At partner rank zero the whole plane kills the middle readout and \(cB=0\), a contradiction.
* At partner rank one, the adjoint of the **concatenated** mismatch confines every channel readout to the same row line \(g\). At least two independent rows kill the common middle readout. The resulting \(c\)'s exhaust \(\operatorname{rowspan}(\operatorname{diag}(g,g)B^{-1})\). The saturated outer equation has the same \(2\times2\) multiplier subblock in both channels, giving the stated augmented rank cap of two. No second saturated equation is used.

For the finite patch \((1,t)\), the checker builds the augmented block symbolically over \(\mathbb Q(i)[t]\), rather than using the generator's four-point interpolation. It computes the archived selected minors directly and checks a Bézout combination identically equal to one. At \((0,1)\) it reconstructs the augmented matrix and verifies rank four. No complex projective line or metric signature is dropped. This verifies the exclusion, not any result for the four smaller-mismatch pairs.

[Exact independent audit](../../../scripts/offshell11/p05_doublet_carrier_rank3_partner_line_audit.py) · [Receipt](p05_doublet_carrier_rank3_partner_line_audit-20261202.json).
