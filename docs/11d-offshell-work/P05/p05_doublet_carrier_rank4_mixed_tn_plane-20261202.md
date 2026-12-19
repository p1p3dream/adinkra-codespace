# P05: The TN two-plane is fixed in the full-rank-four mixed mismatch chart

At total and visible rank four, consider \((s_L,s_R)=(0,1)\) or \((1,0)\) with physical outer projection rank two. **For each projective graph line on the rank-one side, the common visible four-plane's two-plane in \(TN\) is uniquely pinned by the literal probes.** The finite patch and infinity are both covered. This is not a metric or full tensor pass.

The zero partner forces zero common middle graph and a single physical line in each outer slot. Outer projection rank two means the two source covectors are independent. On the rank-one side, the augmented mismatch row space has dimension at most three and projects onto the original graph line. Its probe-only slice therefore has dimension at most two. The middle channel contributes a raw rank-two outer-probe response with row space \(\rho(g)=\operatorname{span}(gT_A,gT_D)\), where \(g\) is the original graph line. Exact rank two at every projective \(g\) was proved in the rank-three mixed-mismatch test. Hence the probe-only slice projects injectively onto \(\rho(g)\) in the four outer probes.

The visible plane contains a two-plane in \(TN\). For any row \(q\) in it, the middle-channel probe entry has zero outer component and zero graph, so it vanishes by that injectivity. Its invisible rows are fixed on this two-plane. Its two remaining probe rows require
\[
 qA\in\rho(g),\qquad qB\in\rho(g).
\]
Since \([A,B]\) has rank six, write \(q[A,B]=(\alpha E,\beta E)\), where \(E=[gT_A;gT_D]\) and \(\alpha,\beta\) are two-entry rows. With \(N\) the two-column kernel basis of \([A,B]\), the condition is
\[
 (\alpha,\beta)\operatorname{diag}(E,E)N=0.
\]
The \(4\times2\) coefficient matrix has rank two at every \(g\). The checker certifies a Bézout combination equal to one of selected quadratic minors at \(g=(1,t)\) and verifies rank two at \((0,1)\). Thus the allowable \(q\)'s have dimension exactly two. An arbitrary two-plane in the TN kernel is no longer a variable in this mixed chart.

Outer projection rank one is not tested here. No shared inverse metric was chosen, and the remaining visible lifts, original cores, and tensor cross conditions still have to pass.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_mixed_tn_plane.py) · [Receipt and projective minors](p05_doublet_carrier_rank4_mixed_tn_plane-20261202.json).
