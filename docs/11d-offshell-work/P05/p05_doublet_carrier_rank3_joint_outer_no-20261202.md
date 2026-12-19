# P05: Both-saturated rank three is excluded by the joint cross pencil

**The joint \(10\times26\) pencil has rank at least eight for every pair of complex multipliers.** The required rank is at most seven. This excludes the entire rank-three \((s_L,s_R)=(2,2)\) branch of the fixed \(c=0\) returns, for all metric signatures and all multiplier ranks. The proof is over the complex locus and does not remove any low-rank charts by assumption.

## Fixed row-space obstruction

In the archived six-probe, invisible-eliminated equations, write the two full pencils as \(T_i^0-\Delta_i\operatorname{diag}(Y_i,Y_i,Y_i)E_i\). Their \(16\times16\) constant matrices \(T_i^0\) are invertible. Right normalization gives
\[
 u=u\Delta_i\operatorname{diag}(Y_i,Y_i,Y_i)R_i,\qquad
 R_i=E_i(T_i^0)^{-1},\qquad i=L,R
\]
for any row \(u\) in the common left kernel. Split the visible rows into outer slots \(A,D\) and middle slots \(B,C\).

1. The two outer channel readouts of \(\Delta_i\) see only \(A,D\). The two middle-channel columns of each \(\Delta_i\) see only \(B,C\) and span the **same** two-dimensional space on the two sides.
2. Suppose \(u\) annihilates that common middle readout. Its outer part is then supplied solely by the two outer channels of each normalized equation. In \(R_i\) the outer columns of those channels are supported only in the first two rows of each six-row channel. Thus \(u_{\rm outer}\) lies in the fixed four-dimensional row space of \(R_i\) restricted to those four rows and eight outer columns, regardless of \(Y_i\).
3. The two fixed outer row spaces are complementary: stacking their four-row bases gives an invertible eight-square, with determinant
\[
 \frac{2365214480898722818600801976260844987051695482574869}
 {16978956504175935140938943179661475982004142276368}.
\]
Consequently \(u_{\rm outer}=0\). All graph readouts of \(u\) now vanish, so the normalized equation gives \(u=0\).

The common left kernel therefore injects into a two-dimensional middle readout and has dimension at most two. A common three-plane cannot exist.

## Match to the archived joint pencil

The checker verifies the raw-to-quotient identities as well as the row-space determinant. The joined graph image has dimension ten. Its quotient fixes six independent rows of the \(16\times32\) raw pencil, regardless of multipliers. Restricting to their kernel gives precisely the archived \(10\times26\) pencil in graph coordinates. Therefore raw rank equals six plus reduced rank. The common-kernel bound forces raw rank at least fourteen, hence reduced rank at least eight.

No metric fit is needed for this obstruction. It does not decide a single saturated side \((2,0),(0,2),(2,1),(1,2)\), mismatches at most one, higher ranks, or other returns.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_joint_outer_no.py) · [Receipt](p05_doublet_carrier_rank3_joint_outer_no-20261202.json) · [Exact normalized arrays](p05_doublet_carrier_rank3_joint_outer_no_matrix-20261202.json).
