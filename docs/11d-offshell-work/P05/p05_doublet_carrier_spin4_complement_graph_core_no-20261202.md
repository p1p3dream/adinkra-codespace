# P05: Exact closure of the outer-zero rank-two graph/core branch

**No common plane exists on the current outer-zero graph/core branch.** The obstruction is an exact six-column annihilator on the \((1,3)\) tensor side alone. It does not assume an invisible rank, a chiral rank cap, or positivity of the rank-two high block. It does not exclude the branch where the rank-one core is in the outer block, or any higher-rank construction.

## Independent replay of the literal equations

The checker rebuilds the graph equations and spectator traces from the sealed joint transfer, and verifies the archived affine solution and full-rank null chart. In the left seven-column parity notation, add column pairs \((0,5)\) and \((2,4)\). In the original adapted cross rectangle, these are columns \((0,10),(1,11)\) and \((4,8),(5,9)\) for the two parities. The signs are both additions on this side.

All chiral entries cancel in those two sums. The two parity coefficients agree, and the imaginary invisible coordinates carry the negative imaginary multiple of their real counterparts. Thus the two canceled rectangles are literally \(B_\ell+V_\ell P W\), with one common \(W\) in the two sums. Here \(W\) represents the conjugated invisible rows in the plane coordinates; any Hermitian middle signature can be absorbed into \(W\). No division by \(W\) or a chiral coefficient is used.

With \(R_a=(K_a TN)^\dagger S_0^{-1}\), order the four rows as \((1,0),(1,2),(2,0),(2,2)\) in (canceled pair, outer channel) notation. Put \(T_j=R_a B_\ell\). The exact coefficient comparison is
\[
 R_a V_\ell
 =\lambda_j G_{00}
  +d_j(G_{00}-G_{22})+e_jG_{02}+f_jG_{02}^\dagger ,
 \qquad \lambda=(-1,1,-i,-i).
\]
The coefficients \((d,e,f)\) in this order are \((0,1,0),(-1,0,-1),(0,-i,0),(i,0,-i)\). The three discarded compressions are exactly the outer-core conditions, including the adjoint of the off-diagonal one. They vanish after compression by the same \(P\). The canceled cross equations therefore imply
\[
 P^\dagger T_j=-\lambda_j(P^\dagger G_{00}P)W .
\]
Eliminating that common right-hand side gives
\[
 P^\dagger [\lambda_0T_1-\lambda_1T_0,\ 
             \lambda_0T_2-\lambda_2T_0,\ 
             \lambda_0T_3-\lambda_3T_0]=0 .
\]
The six-square matrix has exact determinant
\[
 -162673272991225835201014171/432606796171211501603352000 .
\]
Thus \(P=0\), contrary to rank two. This closes the branch before the chiral rank caps or later bottom equations.

## First unforced hypothesis for a broader rank-two test

The graph and swap-even support are **forced** at this rank by the two full \(16\times16\) square caps; they are not the next assumptions to change. The literal square baseline is congruent to \(\operatorname{diag}(S_0,0_2)\), and the update has the same three factors. For any rank-two visible factor, Schur rank cancellation gives
\[
 \operatorname{rank}(S_{\rm square})
 = 14-6+\operatorname{rank}\begin{pmatrix}0&-L\\-L^\dagger&C\end{pmatrix}.
\]
Here \(L\) is the graph mismatch and \(C\) the six-square core. A rank-nine cap forces the bordered matrix to have rank at most one. Its zero principal corner implies \(L=0\): a Hermitian rank-one matrix with that corner zero has the associated rows and columns zero. A visible factor of smaller rank cannot meet the cap.

Independently computing the two graph maps on **all 16 visible input coordinates** gives individual ranks six, joint rank ten, and a joint kernel exactly equal to the six-dimensional \(TN\) embedding. Thus neither an alternative visible swap parity nor a different rank-two middle signature evades the graph restriction. On that kernel the core splits into the outer \(4\times4\) and middle \(2\times2\) blocks. Rank at most one does **not** force the outer block to vanish. The first unforced assumption to release is precisely outer-zero: the remaining rank-two branch has an outer rank-one core and middle core zero. The present obstruction does not test it.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_graph_core_no.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_graph_core_no-20261202.json) · [Literal cancellation and annihilator matrices](p05_doublet_carrier_spin4_complement_graph_core_no_matrix-20261202.json).
