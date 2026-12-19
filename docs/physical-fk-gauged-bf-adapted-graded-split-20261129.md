# The graded BF refinement splits off the old defect

29 November 2026.

The [graded \(1/9\)-form BF refinement](physical-fk-gauged-bf-graded-origin-20261129.md) has an exact constant field change that splits its supercharge, action, and actual gauge into the original component system and a separate graded BF module. The original OO cancellation in the chosen old coordinate slice remains valid, but the decoupled old invariant summand still has the original gravitino closure defect. This distinction is decisive for deciding which new auxiliary maps can repair it.

In the adapted field chart, a genuine even-and-odd tensor attachment supplies all missing even BF translation with **zero new mixed terms** at every momentum and preserves all origin equations. It adds no local Euler modes even at nonzero null momentum. It nevertheless cannot supply complete closure because it leaves the old invariant summand untouched.

## Exact adapted split

Use the existing refined \(U_a,V_a\), not their constant-only version and not the subsequent top-form field. Write the original odd entries as \(f\) (old gravitino), \(d_1\) (companion one-form vector-spinor), \(d_9\) (companion nine-form). Define the adapted odd entries
\[
 r=f-d_1,\qquad s=d_1,\qquad
 t=d_9+\widehat Z d_1/2-\widehat Z f.
\]
The inverse is \(f=r+s\), \(d_1=s\), \(d_9=t+\widehat Z(r+s/2)\). This is a constant Lorentz-covariant isomorphism. The \(\widehat Z\) gives only the literal extraction \(D_F\widehat Z=-E\), with no momentum inverse.

In these coordinates the odd kinetic becomes exactly
\[
 \operatorname{diag}\!\left(E,\begin{pmatrix}0&D_F\\D_F^{\mathsf T}&0\end{pmatrix}\right),
\]
on \(r\) and \((s,t)\). Indeed the \(sEs\) and \(rEs\) terms from \((r+s)^{\mathsf T}E(r+s)\) cancel the \(\widehat Z(r+s/2)\) terms in the companion pairing. The same computation uses the sign appropriate to the formal adjoint, since the coordinate change is constant and \(E(p)\) is symmetric at fixed \(p\). The even kinetic was already split. This is also an actual polynomial gauge split: \(r\) and \(s\) have independent spinor-gradient images, and \(\widehat Z\) carries their gradients into the polynomial nine-form gauge by Koszul exactness and \(EG_\psi=0\). The inverse field change gives the converse inclusion of gauge images.

The supercharge is \(Q_{\rm old}\oplus Q_{\mathcal E}\), on \((B,r)\) and on the graded module \(\mathcal E=(A;s,t)\). This holds as a polynomial identity for every charge. On old \(B\) the only adapted odd output is \(r=F_a B\), while on \(A\) the only adapted odd output is \(s=L_a A\). The old even output from the odd fields is \(B_a(f-d_1)=B_a r\). The remaining output on \(A\) is
\[
 Q_{\mathcal E,a} t=U_a(0,t)=
 \binom{-T_a^{\mathsf T}D_F t}{-P_a^\sharp t},
 \qquad Q_{\mathcal E,a} s=0 .
\]
All other terms cancel using \(V_a=(I,\widehat Z/2)^{\mathsf T}L_a\), \(M_a+U_a(0,\widehat Z)^{\mathsf T}=0\), and \(M_a+U_a(I,\widehat Z/2)^{\mathsf T}=0\). In particular the even \(\mathcal E\) square vanishes for every ordered pair, because its first output is in \(s\). This identity is stronger than an origin cancellation.

The originally tested old odd slice has \(d_1=d_9=0\), hence adapted image \(r=f,\ s=0,\ t=-\widehat Z f\). It is not the invariant \(r\) summand. The previously verified old-coordinate OO cancellation is a statement about that original compression, not a correction to the restriction of \(Q\) on the invariant summand.

## A genuinely graded attachment with no new mixed residual

Keep the nonpropagating two-slot \(W=C_{\rm ch}\oplus(V\otimes C_{\rm ch}^\vee)\) and \(J_W\) of the [tensor translation test](physical-fk-gauged-bf-tensor-translation-attachment-20261129.md), with \(j_x=(x,0)\) and \(j_x^\mathsf T J_W j_y=\kappa(x,y;p)\). Unlike the odd-only attachment, tensor the **whole** invariant graded BF module:
\[
 N=\Pi(\mathcal E\otimes W),\qquad
 K_N=-\mathsf P_{\mathcal E}K_{\mathcal E}\otimes J_W,\qquad
 Q_x^N=-Q_{\mathcal E,x}\otimes I.
\]
Here \(W\) is ungraded, \(\Pi\) exchanges parity, and \(\mathsf P_{\mathcal E}\) is the parity sign. Use the tensor-factor actual gauges with the inherited reducibilities. The formal symmetry class of \(K_N\) is the required exchanged one since \(J_W^\dagger=-J_W\). The nonzero-momentum field quotient is the tensor of the field quotients. Both pairings are nondegenerate on their actual quotients at all nonzero momenta, so \(N\) has zero Euler kernel modulo gauge including at nonzero null momentum.

On \(\mathcal E\oplus N\), set
\[
 {\cal Q}_x=
 \begin{pmatrix}
 Q_{\mathcal E,x}&Y_x\\
 X_x&-Q_{\mathcal E,x}\otimes I
 \end{pmatrix},
 \qquad X_x=I_{\mathcal E}\otimes j_x,\quad
 Y_x=I_{\mathcal E}\otimes j_x^\mathsf TJ_W.
\]
These are odd and preserve the displayed gauges: the factor gauge on \(\mathcal E\) is carried through by either map, and \(J_W\) kills the \(W\) gauge on the return. With the formal Ward convention \(Q^\dagger K+\mathsf P KQ=0\), the cross relation is exactly \(X_x^\dagger K_N=-\mathsf P_{\mathcal E}K_{\mathcal E}Y_x\). For the internal block use \(Q_{\mathcal E,x}^\dagger\mathsf P_{\mathcal E}=-\mathsf P_{\mathcal E} Q_{\mathcal E,x}^\dagger\) and the inherited Ward identity. Thus all arrows are compatible with the same separate graded action.

The mixed anticommutators vanish exactly at every momentum, because \(X_x,Y_x\) are identity maps on the \(\mathcal E\) factor and the \(N\) internal supercharge has the opposite sign. For example, in the upper right block \(Q_{\mathcal E,x}Y_y-Y_y(Q_{\mathcal E,x}\otimes I)=0\) after symmetrizing the two charges. The former attachment's constant odd mixed obstruction is absent. The \(\mathcal E\)-to-\(\mathcal E\) anticommutator gains
\[
 Y_xX_y+Y_yX_x=2\kappa(x,y;p)I_{\mathcal E}.
\]
In particular it supplies all even BF translation, since the former ordered even square was exactly zero. This does not claim odd or new diagonal AA closure away from the origin. At the origin \(Y_x(0)=0\), and the remaining \(Q_{\mathcal E}(0)\) products vanish because \(t\) returns only to \(A_9\) and \(L_a(0)\) kills \(A_9\). This gives the full coupled origin equations with the same action-compatible maps.

The dimensions are \(1{,}320\mid640\) for \(\mathcal E\) and \(40{,}960\mid84{,}480\) for \(N\) at nonzero momentum. The total including the ordinary old system is \(42{,}455\mid85{,}440\), not a full-32 inventory.

## Exact stopping condition

The old invariant summand \((B,r)\) still carries the old component polynomial charge. At \(p=e_0\), \(a=b=0\), its gravitino-to-gravitino anticommutator minus translation has literal coefficient \(-2\) at input and output 33. That is a transverse vector-spinor slot and the actual old gauge is entirely in vector slot zero. The independent auxiliary gauge cannot remove it, by the established gauge split. This forbids **any** further extension confined to \(\mathcal E\) and its new tensor companions from curing full closure, regardless of auxiliary size. A successor has to couple to the old invariant copy in this chart or change the presentation so that there is no such invariant old summand. It must then recheck the original compressed bridge, action, and null spectrum.

The [exact receipt](../results/component_euler_action_signature_20261129/bf-graded-refinement-split-exact.json) verifies the transverse coefficient from literal old \(BF,FB6\) and archived half-translation, and checks the orthogonal split, Ward signs, and coupled tensor products in a compact two-charge polynomial control. The full-dimensional identities use the factorizations above, not extrapolation from that control. This does not alter the separate frozen \(F/K\) results or establish irreducibility.
