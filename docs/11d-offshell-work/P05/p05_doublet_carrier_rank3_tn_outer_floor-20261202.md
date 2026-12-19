# P05: An exact outer-core rank floor on the double-zero graph chart

At rank three with \((s_L,s_R)=(0,0)\), each tensor's outer \(6\times6\) core has rank **at least two**. This is independent of the nonsingular signature on the shared visible factor. It rules out outer ranks zero and one throughout this smaller-mismatch chart, not the whole chart.

The two literal graph maps have joint rank ten on 16 visible coordinates and their kernel is the six-dimensional \(TN\). On that kernel the outer channels have disjoint four-row supports and the middle channel lives on a separate six-row block. In one tensor side let \(A,B:\mathbb C^3\to\mathbb C^4\) be the two outer-channel matrices of the visible factor. The outer core has form
\[
 \begin{pmatrix}
 D-A^\dagger S_{00}A & -A^\dagger S_{02}B\\
 -B^\dagger S_{02}^\dagger A & D-B^\dagger S_{22}B
 \end{pmatrix},\qquad D=J^{-1}/4 .
\]
Here \(S_{02}\) is the invertible four-square cross block of the pinned inverse baseline. The checker binds that invertibility and the literal block support on both sides.

If \(A,B\) both have rank three, the cross block has rank at least \(3+3-4=2\), since \(S_{02}\) is invertible. If both are deficient, a nonzero vector in each channel kernel is sent to a nonzero \(D\)-image in its own output channel, giving two independent image vectors. If just one is deficient, rank at most one would force the entire core image into that channel, so the cross block must vanish by Hermiticity. The deficient channel must have rank at least two: its channel kernel is injected by \(D\) into an image of dimension at most one. But the cross block then has rank at least \(2+3-4=1\), a contradiction. This exhausts all channel ranks.

The remaining pairs of outer and middle core ranks on either side are \((2,0),(2,1),(2,2),(3,0),(3,1),(4,0)\). In particular, both squares already have rank at least seven. The remaining columns may add at most one cross escape at total core rank two, and none at total core rank three or four. This is an exact narrowing of the \((0,0)\) chart; mixed mismatch pairs and those remaining core ranks are not decided.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_tn_outer_floor.py) · [Receipt and literal arrays](p05_doublet_carrier_rank3_tn_outer_floor-20261202.json).
