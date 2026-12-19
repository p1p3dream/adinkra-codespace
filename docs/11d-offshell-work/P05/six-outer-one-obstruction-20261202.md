# P05: The rank-one outer core is impossible for the fixed rank-two test

The left tensor alone excludes the other possible core placement for rank-two Hermitian H33 with the fixed c=0 returns. Together with the [literal graph and outer-zero proof](p05_doublet_carrier_spin4_complement_graph_core_no-20261202.md), this closes the rank-two case, not the roster.

**Why the normalization is exhaustive.** Write the rank-one outer core as \(C=\epsilon q q^\dagger\), with \(q=(q_0,q_2)\) in two channel blocks and \(\epsilon=\pm1\). Write \(A=P^\dagger\) for the two rows of plane coordinates. Because the middle core is zero and the channel weights are 4,2,4, the unshifted outer form is \(\operatorname{diag}(D,D)\) with \(D=AG_{11}A^\dagger/2\). For a free change of the plane basis, both core blocks transform by the same congruence; no assumption that \(D\) is positive, or diagonal in the new basis, is necessary.

As in the outer-zero proof, cancel the chiral columns on the left tensor to obtain two pairs of base matrices \(T_j\). The checker verifies that each stacked visible matrix equals the uncompressed outer Gram times the corresponding pair of scalars from \(\lambda=(-1,1,-i,-i)\). On compression the outer Gram differs from \(\operatorname{diag}(D,D)\) by \(C\). Compatibility on the outer radical requires each stacked cross residual to lie in the image of \(C\). Absorbing this common image contribution, the four necessary equations become
\[
 A T_j=\lambda_j H+q_{a(j)}s_{l(j)},\qquad
 a(j)=(0,2,0,2),\quad s_{l(j)}=(u,u,v,v),
\]
where \(H\) is common and \(u,v\) are rows with two parity entries each. For necessity they can be treated as unrestricted. Elimination of \(H\) puts the columns of \(AM\) in the span of \(q_0,q_2\), for the same invertible six-square \(M\) as in the outer-zero proof. Since \(A\) has rank two, the two vectors span. An invertible plane basis change can therefore send them to the two standard columns without losing any branch.

**The rank contradiction.** In that basis the four displayed equations are linear in \(A,H,u,v\). Eliminating the latter three leaves exactly four complex dimensions of possible \(A\). Write \(A=\sum_i a_i A_i\) in the archived basis. The outer core is a linear function of the lifted coefficients \(m_{ij}=a_i\overline{a_j}\); its four blocks have kernels \(G_{11}/2-G_{00},-G_{02},-G_{02}^\dagger,G_{11}/2-G_{22}\), multiplied by \(A_i\) and \(A_j^\dagger\) on the left and right. The resulting 16-by-16 coefficient map is exactly invertible. Its unique solution for the target \(q q^\dagger\), with \(q=(1,0,0,1)^\mathsf T\), has rank **four**. Changing the sign negates that solution without changing its rank. An actual nonzero \(a a^\dagger\) has rank **one**. No chiral rank bound, invisible invertibility, positivity assumption, or solve of the bottom equations is needed.

**Scope.** The two rank-nine square caps force the six-dimensional joint graph at rank two. Its core is block diagonal and has rank at most one: either its outer block vanishes (already excluded), or its outer block has rank one and its middle block vanishes (excluded here). This argument does not cover rank-three or larger H33, other rosters, or other return maps.

[Exact checker](../../../scripts/offshell11/p05_six_outer_one_obstruction.py) · [Replayable coefficient matrices and unique lift](six-outer-one-obstruction-20261202.json)
