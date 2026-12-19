# First additional six-word source row at theta nine

**Result.** One actual theta-nine six-word source row is independent of the sealed theta-seven chart and is exactly solvable together with its 42 rows. A genuine vector primitive (C_{10}) has new-row coefficient **(-576)** and zero old top. The expanded square has unit determinant **21535 mod 65521**. This is a one-row extension, not the full theta-nine source match.

## The prescribed projection is not automatic closure

Use the pinned (d_k=q_0+M_k) convention, (x=Phi(k;ell^2)), and (y=d_kx=Phi(k;E_{m met}(k)ell^2)). The degree rule gives
[
 y_6=Phi_0(E_{m met}(k)ell^2),qquad
 y_8=Phi_1(k;E_{m met}(k)ell^2).
]
These are the full finite comparison coefficients, not the truncated bosonic path. For a six-radical word (a_R), the actual raw (x) and (y) are both killed by (a_R). The pinned charge equation is (a_R v=(partial_alpha a_R)x) modulo gauge. Since (a_R) is even and (partial_alpha a_R) is odd, applying (d_k) gives (a_R Y=-(partial_alpha a_R)y) for (Y=d_kv). Equivalently the six-radical projection of (Y) is that of (-Theta y). At theta nine the prescription is therefore (T_9Y_9=-T_9(Theta y_8)), where (T_9) keeps the radical-spectator half, six radical and three active theta factors, and zero radical lambda factors.

Take (lambda=a=e_{16}+i e_{18}), spectator (v=e_{20}) in the convention (Theta(v)=v^TC	heta), and the ordered theta word
[
 (0,1,2,4,5,6; 17,20,21).
]
Here (Theta(e_{20})=	heta^5). Its insertion before the four lower labels is even, so the required scalar is **minus** the (y_8(a)) coefficient of ((0,1,2,4,6; 17,20,21)). As an independent charge-operator sign check, the ordered six derivatives extract with sign (-1), the five derivatives with sign (+1), and removal of (R_5) has suffix sign (-1). These give the same negative prescription. The numeric (y_8) scalar is left in the actual (Phi_1) circuit; the new row lift below works for every value of this specified scalar.

Automatic closure instead gives (q_0Y_9=-M_kY_7), not coefficient matching at theta nine. Once (Y_5=q_0A_6), (Y_7=M_kA_6+q_0B_8) are fixed, one may still write (Y_9=M_kB_8+q_0C_{10}) at this degree. Indeed (Y_9-M_kB_8) is (q_0)-closed and the zero-momentum resolution has no ((	heta,	ext{internal})=(9,13)) homology. This degree argument does not assert the remaining source rows or make the higher (Y) coefficients unique.

## Exact one-row extension and retained kernel

Let (K=	heta^TC	heta/2). Use the following covariant primitive, with each four-index tuple increasing, its contracted indices raised by the Lorentz metric:
[
 C_{10}(v)=K^4
 sum_I(lambda^TCGamma_{2kwedge I}lambda)
 sum_{I=Jsqcup J', |J|=|J'|=2}
 operatorname{sgn}(J,J'),
 (v^TCGamma^J	heta)(lambda^TCGamma^{J'}	heta).
]
Here the raising convention is one per contracted index, not two. The formula is a global Spin(11)-equivariant vector construction with the actual fixed vector (2k) inserted. It is compact invariant and invariant under all nine null rotations in the fixed little group, since they fix (k). It is a polynomial on the ordinary cone. Its Euler (d_kC_{10}) obeys closure and the cubic identities without imposing an equation of motion. Its theta eleven companion is not constrained in this test.

The literal momentum wedge at (a) is supported only on (	heta^{16},	heta^{18}). The chosen theta-nine word has neither. Thus the new row annihilates (M_kB_8) for **every** (B_8), including the whole prior top kernel and the subtracted diagonal primitive. This is not a test of the particular modular top preimage. Since (d_k C_{10}) starts at theta nine, its old 42 rows vanish by degree. At the selected raw coefficient (q_0 C_{10}=-576), an exact Gaussian integer. The checker compares direct exterior contraction against the differentiated product on the complete evaluated polynomial and then checks the separate signed summand for this row.

Consequently, adjoining this one primitive to the [sealed genuine square](p05_full32_metric_b8_curvature_pilot-20261203.md) gives a block-diagonal row matrix with last entry (-576). The first block solves the previous 42 equations, with the archived diagonal subtraction restored. The new primitive then matches the theta-nine scalar by multiplication by its required value divided by (-576). This works with (A_6=0) as a genuine control and, more generally, for any (A_6) and (B_8) on the earlier affine solution space. No (A_6) or top-kernel freedom was discarded for necessity. This is the next higher degree in the six-radical source family, not a claim that all earlier low-word or other mixed source conditions have been exhausted.

[Receipt](p05_full32_metric_theta_nine_source_row-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_theta_nine_source_row.py).
