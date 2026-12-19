# Contravariant word continuation of the 22111 metric block

**Result.** All sixteen ((2,2,1,1,1)) highest-copy pairings are now evaluated on the genuine traceless chart. This continuation adds the fourteen missing pairs; it does not replay either of the archived ((0,0),(1,0)) pairs. The union of computed traceless directions has rank 11 modulo 65521, up from 9, giving a characteristic-zero lower bound of 11. The joint span with the scalar block is unchanged modulo this prime. Other highest types remain open.

## Small contravariant Gram instead of ambient pivot elimination

Use the actual transverse Weyl reversal (U) of the pinned frame and the Euclidean-transpose pairing (B(x,y)=langle x,Uyangle), which pairs identical weights. For the normalized simple lowering and raising matrices (F_j,E_j), the literal transpose gives
[
 B(F_jx,y)=c_jB(x,E_jy),qquad c=(-1,-1,1,1,1).
]
The vector action is obtained from the same Clifford commutator, so the identity holds on every spin and vector tensor slot. The actual Chevalley relations ([E_i,F_j]=delta_{ij}H_i) fix the coroot coefficients in the chosen normalization.

At each needed weight, generate candidates (F_j u) using the already certified parent bases. Commute (E_i) across (F_j) to compute their raising matrices in those bases, and evaluate each Gram row as (c_i B(u,E_i F_jv)). Its rank is checked against the Freudenthal multiplicity, and a unit principal minor chooses literal lowering words. Recursion from highest norm one is shared by isomorphic copies; projection on each copy uses its own saved highest vector and highest norm. No copy coefficients are shared. The former rank work on large ambient coefficient vectors is replaced by Gram matrices of size at most 42, on weight spaces of dimension at most 20.

For ((2,2,1,1,1)), the plan contains 801 word nodes across 234 prerequisite weights, including the 36 supported chart weights of total dimension 148. The other chart weights have zero character multiplicity for this matched type. The saved highest input and output hashes and the old orthogonalization are checked before selecting a new pair. On one nonzero right copy, literal descent independently gives Gram determinant 38802 in doubled weight ((4,-2,2,-2,-4)), agreeing with the abstract Gram multiplied by that copy's highest norm 44112. Each chart evaluation uses the same exterior insertions and signs as the archived frontier.

## Budget and remaining test

The first missing right copy ((j=1)), with both left partners, took 1.49 s and 168,067,072 bytes peak RSS. Its right evaluation made 1,122,097 moves; both columns vanish modulo the checked prime. The single continuation evaluated right copies (2,dots,7). Across pilot and continuation the right and exterior literal work use 9,314,914 and 7,385,355 moves respectively, within the existing 15M caps. The abstract Gram work is 1,128,403, and the continuation peak RSS is 213,516,288 bytes. Mod-zero individual columns are not classified as characteristic-zero zeros.

The 43-column traceless union has rank 11 and diagonal rank 3 at the checked prime. The two independently trace-subtracted controls still add two directions to that traceless union. The scalar-plus-traceless chart ranks ((M,JM,M(ker JM),[Mmid r])) remain ((12,3,9,13)), or ((14,5,9,15)) after adjoining the controls. These are residue ranks, not characteristic-zero upper bounds. There is no new exact residual membership or exclusion, and no angular or (A_6/Y_5) calculation.

[Continuation receipt](p05_full32_metric_b8_traceless_shapovalov-20261203.json) · [Prior frontier](p05_full32_metric_b8_traceless_block-20261203.md) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_shapovalov.py).
