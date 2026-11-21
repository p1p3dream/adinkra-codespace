# New transverse graviton from the degree3 preimage

Bounded construction recipe and proposed smallest certificate. No GPU launch yet. This changes the source preimage; it does not retry the old theta16 graviton orbit.

## 1. Fixed scalar preimage and physical field

Use the sealed scalar preimage b with covariant invariant-tensor coefficients

    b[6,7,10,11,12,13]=(288,-144,-48,8,48,-8).

It has exact radical Weyl degreeN3 and satisfies Ftilde(s)b=m(s), where Ftilde=Fhat/c, c=115075344384000, and m is the actual s3-content image generator. Keep m, not m/s3.

Choose one existing physical transverse metric basis vector h=e0 in the44 block of the bound256 physical module. This is a concrete traceless screen metric, not a scalar or a gauge vector. Use the sealed even physical/Fock join J, J^-1=InvNum/192, and the actual invariant Gram inverse G^-1=I18/18 only to raise the FIRST TWO indices of b's covariant tensors.

## 2. The active right-Q dual join is essential

For the8-mode Fock space define the signed complementary pairing

    C_F[u,v]=(-1)^popcount(u&0xAA) delta_(v,u xor255).

It satisfies C_F²=I, [C_F,Pi]=0, and g_a^T C_F=C_F g_a. For A_a=Pi g_a this gives

    -(A_a)^T C_F=C_F A_a.

The saved J joins A_a to the physical canonical charge combination R'Q/2. Therefore the required right-Q covector column for physical h is

    y=C_F J^-1 h.

It is NOT J^-1 h alone, and an ordinary Spin9 Gram transpose would not prove this charge-dual relation. The proposed certificate checks all16 Fock dual-generator identities and the pairing inverse/parity identities exactly. The existing full16 J joins then give the physical charge join by composition.

For this bosonic h, y has even Fock parity. Thus the inverse active-Morita matrix associated with multiplicity vector a is simply X=a y^T. No hidden odd-column sign is present for this chosen field. For later fermionic fields the graded inverse-Morita sign must be retained explicitly.

## 3. Exact factorized source map

Let C_b be the all-covariant trilinear tensor obtained with the displayed b coefficients, including the saved BFF minus signs. Put U=J^-1 G^-1. In mixed variance the multiplicity tensor is

    B_(i,j,k)=sum_(a,b,c) U_(i,a) U_(j,b) C_b(a,b,c) J_(c,k).

For each first index i, interpret B_i as a radical Clifford matrix and invert its Weyl symbol. Only the560 degree3 masks R occur, by the certified N b=3b identity. Write its exact coefficients beta_(i,R). The full active-Clifford/radical symbol is

    X_h=sum_R [beta_R y^T] tensor r_R.

This is a complete factored inverse-Morita preimage, not an ambient2^32 array. Apply the pinned Phi=H alpha to get a literal ordinary-theta polynomial. Its image under Ftilde is the physical active state h tensor m(s); under Fhat it is c times that state. If the latter normalization is desired exactly, divide the source by the constant c only.

## 4. Source levels and locality boundary

The first multiplicity factor of b lies in the physical128 sector, hence is Fock-odd. The chosen y is even. Thus beta_R y^T has only ODD active Weyl degrees1,3,5,7,9,11,13,15. Combining radical degree3 gives total even D degrees4 through18. Phi=H alpha sends them to ordinary-theta levels

    28,26,24,22,20,18,16,14.

There are exactly13 theta variables in the radical-dual half. The result has the parity needed for the new physical S and lies outside the unchanged transverse source orbit. This is a local-frame source representative over the established coefficient-field/DVR chart. The several theta levels are not silently declared to have the old engineering16 grading. Restoring momentum scaling, removing frame denominators, global Lorentz covariance and membership in the chosen C_sigma remain separate obligations.

No metric gauge relation follows merely from specifying one transverse44 representative. We do not claim a66-component metric map,84/128 joins, a local prepotential gauge complex, or a new irreducibility theorem here.

## 5. Smallest exact level28 witness

Extract only active Weyl degree1 and radical degree3. This requires at most16*560=8960 coefficients for the ONE fixed physical h, not all theta28 masks.

For the active trace dual, g^a=-c_a g_(15-a), c_a=(-1)^popcount(a&5). For the radical degree3 trace dual, raising the three complementary indices and the reversal sign cancel, giving

    beta_R=(product_(r in R)c_r)/256 * trace(W'_barR B),

where barR is the sorted complementary-index mask and W'_R is the Weyl product of g'_a=Pi g_a. For degree3, W'_R=-Pi W_R(g). The active coefficient carries a second normalized trace1/256.

A factored GPU contraction can form16 matrices with first covariant leg y^T g^a U, contract C_b, transform the second/third legs by U and J, then gather each radial trace through its signed partial-permutation word. All8960 final coefficients have one shared exact rational scale. Reduce integer contents only with their recorded denominators. Check direct versus packed Weyl actions independently.

A nonzero coefficient at (a,R) gives the explicit theta28 coordinate complementary to the32-bit sorted D mask R union{16+a}. Account for the minus sign moving one active D past three radical D factors, the derivative-top sign (-1)^sum(indices), and the even total-parity twist alpha. Export the chosen mask, rational Gaussian coefficient, independent replay and all convention checks. A zero result is only a negative level28 witness and does not invalidate the full factored source map.

Scientific arithmetic stays on GPU with pre-product bounds and exact reductions. Memory is a few16*256² Gaussian matrices, not the full source. Four modes and all dependency seals are required after preflight approval.
