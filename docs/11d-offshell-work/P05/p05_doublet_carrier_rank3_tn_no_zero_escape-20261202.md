# P05: The double-zero graph, rank-two core must spend its cross escape

At rank three with \((s_L,s_R)=(0,0)\) and total core rank two, **each tensor must spend its one allowed cross escape on the six fixed chiral-free probes**. Zero escape on those six columns is impossible for every metric signature. This leaves the middle-only and outer-only escape cases, not a full exclusion of core rank two.

The outer core has rank at least two, so at total core rank two the middle block is zero and \(X=2P^\dagger G_{11}P\). If the middle probes are compatible, their two invisible rows are fixed by \(Z=2iP^\dagger T_m\). Substitute this into the four outer probes. The residual before projection onto the outer radical is
\[
 R=\begin{pmatrix}P^\dagger A\\P^\dagger B\end{pmatrix},
\]
where \(A,B\) are fixed \(6\times4\) matrices. Both are injective and their images span six dimensions. If the outer probes are compatible, \(\operatorname{im}R\subseteq\operatorname{im}C_o\), hence \(\operatorname{rank}R\le2\).

Put \(W=\ker R\) and \(K=\ker P^\dagger\). Then \(AW+BW\subseteq K\), with \(K\) three-dimensional. If \(\dim W\ge3\), the two images would have at least three shared dimensions, whereas \(\operatorname{im}A\cap\operatorname{im}B\) has dimension two. Hence \(\dim W=2\) and \(AW\cap BW\) contains a line. Its two preimages \(x,y\) satisfy \(Ax=By\), with \(x,y\in W\). The two preimage planes of \(\operatorname{im}A\cap\operatorname{im}B\) are complementary in \(\mathbb C^4\), verified exactly. Thus \(W=\langle x,y\rangle\) and \(K=\langle Ax,Ay,Bx\rangle\), where \(x=x(\eta),y=y(\eta)\) depend linearly on a single nonzero homogeneous pair \(\eta\).

Let \(f(\eta)\) be a row killing \(\operatorname{im}A\) and \(Bx(\eta)\); \(g(\eta)\) kills \(\operatorname{im}B\) and \(Ay(\eta)\). These nonzero rows are linear in \(\eta\) and both kill \(K\). The rows \((f,0),(0,g)\) therefore correspond to covectors on the compressed outer core and annihilate \(R\). Since \(\operatorname{im}R\) and \(\operatorname{im}C_o\) both have dimension two, the covectors must annihilate the core. In particular, for the fixed outer Hermitian form \(H\) after substituting the middle metric, all four pairings
\[
 fH_{00}f^\dagger,\qquad fH_{02}g^\dagger,\qquad
 gH_{20}f^\dagger,\qquad gH_{22}g^\dagger
\]
must vanish. They are linear in \((\eta_0\bar\eta_0,\eta_0\bar\eta_1,\eta_1\bar\eta_0,\eta_1\bar\eta_1)\). The literal coefficient matrix is invertible on each tensor side, so all four monomials would vanish. This contradicts \(\eta\ne0\), including the projective point at infinity.

The \(16\)-square in this branch has rank seven. The forced cross escape accounts for two more rank directions in the full tensor, so the complementary Schur restriction must be zero for either escape orientation. The proof does not evaluate that restriction.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_tn_no_zero_escape.py) · [Receipt and coefficient inverses](p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json).
