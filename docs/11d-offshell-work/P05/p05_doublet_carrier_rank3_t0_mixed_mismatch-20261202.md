# P05: Exact rank-one-side \(t=0\) exclusions for mixed mismatch pairs

For \((s_L,s_R)=(0,1)\) or \((1,0)\), suppose the rank-one side has zero core on \(\ker L\). Its two physical outer slots \(A,D\) have rank at most one. **If both are nonzero, their source covectors cannot be independent**, for any allowed metric signature. If one slot is zero, only signature \((2+,1-)\) can survive, and the restriction of the inverse metric to the other slot's kernel must be singular. These are scoped exclusions, not a decision for every \(t=0\) shared plane.

The zero-side graph kills the common middle graph readout on both sides. On the rank-one side write \(A=a\alpha\), \(D=d\delta\), with \(a,d\) given by fixed four-by-two maps on the same nonzero homogeneous line parameter from the coframe. The two outer graph channels are \(Q_0A,Q_2D\) and their nonzero restrictions are injective on the physical line. All of the middle channel is in \(\ker L\). In the top eight baseline rows its image is \((D,-A)\); the two outer channels send \(\ker\alpha,\ker\delta\) into the separate four-row groups. Call those restricted maps \(\beta,\gamma\).

If both slots are nonzero, each restricted outer map is injective. For example, if \(x\in\ker\alpha\) satisfies \(\beta x=0\), its entire first channel image vanishes, and the \(t=0\) identity forces \(M^{-1}(x,0,0)\in\operatorname{im}L^\dagger\). The latter line has a nonzero last-channel component. Since \(M^{-1}\) is block diagonal and nonsingular, this forces \(x=0\). The other channel is identical with roles exchanged.

Let \(S_{00},S_{22},S_{02}\) be the two diagonal and cross four-squares in the top inverse baseline. Cross invariance of the core gives \(\beta^\dagger S_{02}\gamma=0\). If \(\alpha,\delta\) were independent, pairing the two outer kernels against the entire middle channel gives
\[
 \beta^\dagger S_{00}d=\beta^\dagger S_{02}a=
 \gamma^\dagger S_{20}d=\gamma^\dagger S_{22}a=0 .
\]
The invertible cross block and the rank-two images imply \(a\in\operatorname{im}\gamma\) and \(d\in\operatorname{im}\beta\). It follows that the four pairings \(d^\dagger S_{00}d,\ a^\dagger S_{22}a,\ d^\dagger S_{02}a,\ a^\dagger S_{20}d\) all vanish. Their coefficient matrix in the four entries of the line parameter times its adjoint is invertible on both sides. This is impossible for any projective point, including infinity.

If one slot, say \(A\), vanishes, its entire first channel lies in \(\ker L\). Its top image must have rank three and carry the inverse metric, but \(S_{00}\) has inertia \((3,1)\), excluding negative index at least two. Orthogonality to that three-dimensional image cuts the last channel's image on \(\ker\delta\) to dimension at most one against the invertible cross block. Thus \(X|_{\ker\delta}\) is singular, excluding positive-definite \(J\). The mirror case exchanges the slots.

The partner's graph equation was used exactly. Its core cap and cross/Schur conditions can only remove more candidates and have not been used to assert feasibility anywhere. The two nonzero but dependent slots and the surviving singular restriction case are not decided. The \((1,1)\) case and original-side \(t=1,2\) are not addressed.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_t0_mixed_mismatch.py) · [Receipt and exact inverses](p05_doublet_carrier_rank3_t0_mixed_mismatch-20261202.json).
