# Exact \(D_2\) stabilizer identity closes the selected momentum block

**Result.** \(D_2(B_8)=0\) for every compact-equivariant \(B_8\) of lambda degree three, linear in the spectator, at the specified evaluation. This is an exact identity, not a modular kernel statement or a new choice of top lift. Combined with the sealed six-row correction and the independent \(D_1\) identity, it certifies one common characteristic-zero \(B_8\) for the 42 top equations, the old beta row, and all 91 rows of the selected two-complement block.

## Exact identity

Let \(f(v,w)=B_8(a,v)[w]\) for an exterior test word \(w\), with \(a=e_{16}+i e_{18}\). Compact covariance means
\[
B_8(ga,gv)[gw]=B_8(a,v)[w].
\]
For a compact Lie generator \(L\) in the complexified stabilizer with \(La=0\), differentiation therefore gives
\[
f(Lv,w)+f(v,Lw)=0.
\]
The second action is the derivation on the six radical and two active exterior factors; the first action is on the spectator. This applies to every genuine compact-equivariant primitive, regardless of its ambient Lorentz type.

Use the literal three line generators \(H=(J_0+J_1,J_0-J_2,J_3)\) from the four archived torus planes. Their eigenvalues on \(a\) are \((0,0,-i)\). The factor from the cubic lambda slot is therefore \((0,0,-3i)\). A test tensor in the joint torus eigenspaces contributes only in the relative weight \((0,0,3)\), including the spectator in the argument weight. The checker verifies the line characters directly, constructs the integral Gaussian torus basis \(X\) with \(X^\dagger X=64I\), and expands the raw \(D_2\) argument, with radical word \((0,1,2,3,4,5)\) and spectator \(e_{20}\):
\[
-2i(e_{24}\wedge e_{29})+(e_{24}\wedge e_{31})+(e_{26}\wedge e_{29}).
\]
There are **144 nonzero coordinates** in the surviving weight. Thus a weight-disjointness argument alone does not prove the identity.

The exact certificate writes this projected vector as a sum of **322** stabilizer relation rows. Each row is the ordinary action of one of 21 displayed compact linear combinations of \(\Gamma_i\Gamma_j\), \(2\le i<j\le10\), on one adapted tensor \((m_{\rm rad},m_{\rm act},v)\). The supplied coefficients are Gaussian integers. The checker reconstructs the raw generators, verifies \(La=0\), verifies that every output term has the correct relative weight, and checks all coefficients of the sum over \(\mathbb Z[i]\). All transformed arguments have the same common scale \(16\), which does not change the identity. Adding one to the first multiplier changes four output coefficients.

The search used only a one-step set of 5,740 adjoining relation rows. Peeling rows forced out by a single outside coordinate left 4,808 rows and 5,112 coordinates; sparse elimination used 1,463,475 moves. Neither finite-field solve is used as a proof: the reconstructed row combination is checked independently over Gaussian integers. The earlier zero gauge residues and capped forward runs are not premises. No further gauge minor can gain the \(D_2\) row, since it is identically zero.

## Common lift on the sealed block

In the [previous block](p05_full32_metric_d9_momentum_block-20261203.md), let \(B_T\) be the exact top preimage with the archived diagonal term restored. Let \(R_6\) read beta and the five selected representatives, and let \(G_6\) be the six genuine top-kernel columns in the sealed minor. A common preimage is the exact finite expression
\[
 B_8=B_T+G_6(R_6G_6)^{-1}
       \bigl(R_6 F_{\rm target}-R_6 B_T\bigr).
\]
Here \(F_{\rm target}\) includes the zero beta entry. The unit \(15196\bmod65521\) on \(R_6G_6\) and joint unit \(32929\bmod65521\) ensure that the inverses have characteristic-zero meaning. The correction does not change the top. The two remaining representatives follow from \(D_1=D_2=0\), identities satisfied by the exact target as well. The signed orbit law then gives all 91 coordinates, and the theta-seven top fixes the \(n\)-bearing component as before.

This closes the pinned 91-row block and beta, not other radical sextuples, other spinor/spectator pairs, or higher theta degrees. No previous source or top contraction was replayed.

[Gaussian certificate](p05_full32_metric_d9_momentum_d2_stabilizer-20261203.json) · [Replay receipt](p05_full32_metric_d9_momentum_d2_stabilizer-20261203-audit.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_d9_momentum_d2_stabilizer.py).
