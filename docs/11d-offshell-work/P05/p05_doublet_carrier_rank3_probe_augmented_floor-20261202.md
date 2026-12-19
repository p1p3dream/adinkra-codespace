# P05: The six-probe augmentation forces mismatch rank two on all remaining rank-three charts

At genuine visible rank three, the combined mismatch \(\widehat L\) of the literal \(22\times22\) square cannot have rank zero or one. Its rank under the \(c=0\) cap is therefore **exactly two on each tensor**. This is an obstruction to lower *augmented* mismatch, not a claim that the original mismatch has rank two. It applies on \((0,1),(1,0),(1,1)\), including both middle-line incidence strata and both projective patches.

Write \(Q=U^\dagger\). The three adjoint channel blocks of the augmented mismatch contain the original graph columns \(Q\Delta_a\) and six raw probe columns \(D_a\). Elimination of the physical invisible pair gives the exact equation
\[
 Q T_0=[D_0,D_1,D_2]E,
\]
where \(T_0\) is invertible. This identity does not require a vanishing core. If \(\widehat L=0\), it forces \(Q=0\). If \(\widehat L\) has rank one, use a common row \((g,y)\) in the two graph and six probe columns. For column factors \(q_a\) one obtains \(Q\Delta_a=q_a g\), \(D_a=q_a y\). Consequently
\[
 Q=[q_0,q_1,q_2]\operatorname{diag}(y,y,y)E T_0^{-1}.
\]
Rank three of \(Q\) makes \([q_0,q_1,q_2]\) invertible. Returning to the graph columns and cancelling this factor gives an \(18\times8\) homogeneous linear system:
\[
 \operatorname{diag}(y,y,y)E T_0^{-1}\Delta
       =\operatorname{diag}(g,g,g).
\]
It has exact column rank eight on either tensor side, so the only solution is \(g=y=0\), a contradiction. The checker records and inverts a pinned eight-square minor on each side. No assumptions about the rank, sign, or equality of the invisible factors are used.

The literal six-probe square therefore already has rank nine on a viable solution, and its core vanishes on \(\ker\widehat L\). This seven-dimensional kernel is a subspace of \(\ker L\), of codimension \(2-s\) there. Its isotropy bounds each positive and negative index of \(C|_{\ker L}\) by \(2-s\). In particular:

* An original rank-one mismatch has restricted core rank at most two, and **rank two forces inertia \((1,1)\)**.
* An original zero mismatch has restricted core rank at most four, with each sign at most two. Rank four forces \((2,2)\); rank three forces \((2,1)\) or \((1,2)\).

The full tensor inertia must match the rank-nine probe square, namely \((11-3p,7-3n)\) for the same shared \(J\) of inertia \((p,n)\). The remaining eight columns may add no rank. Neither a shared metric nor a feasible rank-three plane has been inferred.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_probe_augmented_floor.py) · [Receipt and exact minors](p05_doublet_carrier_rank3_probe_augmented_floor-20261202.json).
