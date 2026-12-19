# P05: Split the cross-escape budget on the double-zero graph chart

At rank three and \((s_L,s_R)=(0,0)\), the six fixed chiral-free cross probes split into two middle and four outer probes, in each literal tensor. Their residual ranks add when measured against the square's radical. Thus if the total core rank is two, the one allowed cross escape cannot occur simultaneously in both the middle and the outer groups. When there is no middle escape, the two invisible rows can be solved directly on the zero-middle-core stratum.

Write \(U=TN P\), and let \(Z\) be the \(3\times2\) matrix of the conjugated invisible rows for one tensor. Let \(B_*\) denote the pinned baseline on the six probes, and \(T_a=(K_a TN)^\dagger S_0^{-1}B_*^{\rm top}\). The literal baseline has zero tail after graph subtraction, and the invisible transfer factors through the same channel map, so its tail is also zero on \(TN\). The constants \(T_0,T_2\) vanish on the first two probe columns and \(T_1\) vanishes on the other four. The transfer from invisible rows obeys the same support split. Its middle coefficient before metric weights is \(iI_2\).

For any auxiliary vector \(z\in\ker C\), its associated square radical vector has top part \(-S_0^{-1}Vz\); the map is injective because \(Cz=0\) and \(M^{-1}\) is invertible. Pairing with the chiral-free cross columns replaces \(z^\dagger V^\dagger S_0^{-1}V\) by \(z^\dagger M^{-1}\), cancelling the metric \(J\) in the invisible terms. Since \(C\) itself splits into outer and middle blocks on \(TN\), the probe residual is block diagonal in the two probe groups. Its middle block is
\[
 N_m^\dagger(P^\dagger T_1^{\rm mid}+iZ/2),
\]
where \(N_m\) spans the middle-core kernel. The full escape rank is therefore at least the sum of the two probe residual ranks.

At total core rank two the outer rank floor forces middle core zero. If the middle residual vanishes, \(Z=2iP^\dagger T_1^{\rm mid}\) is fixed and can be substituted in the four outer probes; their residual must have rank at most one. Alternatively, if there is middle escape, it has rank one, the outer probe residual must vanish, and \(Z\) differs from that same specified matrix by rank one. For total core rank three or four the total escape cap is zero, so both probe residuals must vanish. The remaining eight cross probes and the complementary Schur ranks have not been decided.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_tn_cross_split.py) · [Receipt and coefficients](p05_doublet_carrier_rank3_tn_cross_split-20261202.json).
