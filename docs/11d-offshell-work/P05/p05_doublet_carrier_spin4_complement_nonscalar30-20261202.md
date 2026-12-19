# P05: Exact cross-extension obstruction at the fixed enlarged-square witness

The shared PSD rank-two \(H_{33}\) that passes both enlarged \(16\times16\) restrictions **cannot** complete either \(30\times30\) nonscalar tensor restriction at rank nine. Both cross systems are inconsistent at the certified algebraic root, even with unrestricted **complex** chiral entries. The two rank-four caps and bottom Schur equations need not be tested. This excludes only the fixed \(H_{33}\) with its archived invisible-zero lift, not the \(c=0\) roster or other roots and lifts.

## Linear system

Each enlarged square is a certified rank-nine principal restriction. Choose a nine-coordinate principal chart \(J\), let \(A\) be its other seven coordinates, and let \(E\) be the 14 other nonscalar coordinates. At the fixed root, put \(P=D_{JJ}\), \(L=D_{AJ}P^{-1}\). The necessary condition is
\[
 Y_A-LY_J=0,\qquad Y=D_{\mathrm{enlarged},E}.
\]
The two chart choices and exact coordinate order are in the certificate. As the two forbidden blocks are fixed zero, the literal sealed affine transfer makes each \(Y\) depend only on its own chiral block and the fixed \(H_{33}\). In particular \((1,3)\) depends only on \(H_{24}\), and \((3,1)\) only on \(H_{42}\). Both equations must hold for a common solution. Testing the two separately in this relaxation is stronger than needed, since each fails.

Write \(C_A,C_J\) for the raw vectorized chiral coefficient matrices on the two sets of rows, and \(T_s\) for the exact 16-row fixed spectator partial-trace operator. The compressed affine system has 98 cross equations and 16 trace equations. Its augmented form is
\[
 \left[\begin{array}{c|c}
 C_A-(L\otimes I_{14})C_J & -\operatorname{vec}(Y_{A,0}-L Y_{J,0})\\
 T_s & 0
 \end{array}\right].
\]
The matrix formed by stacking the raw cross coefficients and \(T_s\) has exact rank **48**. Its 48 selected spanning columns therefore span the compressed coefficient system at every root value without any numerical rank assumption.

## Root-specific left-null certificate

For each isotype, the receipt selects 49 rows so that the augmented 49-square matrix with these 48 spanning columns and the right-hand side is invertible across a rigorous enclosure of the root. A left-null certificate is then defined on those rows by the signed \(48\times48\) cofactors of the coefficient part, and is zero elsewhere. It annihilates every chiral coefficient column exactly; its contraction with the right-hand side is the nonzero augmented determinant.

The enclosure uses three rounded rational iterations of the already certified contraction, not a new root solve. Each rounding error is accounted for. This gives a radius below \(4.141\times10^{-16}\). The bound on \(H_{33}\) includes the exact row norm of the visible lift \(TN\). Rational Neumann bounds certify the nine-pivot inverses and then the two augmented minors. For each case the augmented bound is below \(1.786\times10^{-5}\), well below one. Pivot proposals can be replayed from the archived rational certificate without numerical inversion.

This proves inconsistency before Hermitian or rank-four constraints, and before the bottom Schur identities. No old-root, full-field, nonlinear or tilt scan was performed.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_nonscalar30.py) · [Receipt](p05_doublet_carrier_spin4_complement_nonscalar30-20261202.json) · [Rational charts and left-null certificate data](p05_doublet_carrier_spin4_complement_nonscalar30_matrix-20261202.json).
