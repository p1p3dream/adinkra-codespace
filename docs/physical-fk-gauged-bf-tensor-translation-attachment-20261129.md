# An odd tensor attachment supplies the even BF translation but fails mixed closure

29 November 2026. This tests a specific nonfactorizing mechanism on top of the [graded BF and ten-form witness](physical-fk-gauged-bf-top-form-translation-20261129.md). It is a coupled subblock result and an obstruction to that attachment, not a general nonexistence theorem.

## A nonpropagating realization of the charge contraction

The old even BF auxiliary block \(A=A_1\oplus A_9\) has the action \(H_B(p)\) and the independent, reducible polynomial wedge gauges already specified. Let \(C\) denote the real charge spinor and introduce
\[
 W=C\oplus(V\otimes C^\vee),\qquad
 d_p(v\otimes f)=p(v)f,\qquad
 J_W(p)=\begin{pmatrix}\kappa(p)&d_p\\d_p^{\mathsf T}&0\end{pmatrix}.
\]
Here \(\kappa(p):C\to C^\vee\) is the symmetric archived half-translation tensor, so \(\kappa(x,y;p)=x^{\mathsf T}\kappa(p)y\) and \(t(x,y;p)=2\kappa(x,y;p)\). The second \(W\)-field is a spinor-dual valued ten-form written in volume-dual coordinates. Its gauge is the contraction \(\iota_p:\Lambda^2 V\otimes C^\vee\to V\otimes C^\vee\), with the successive exterior reducibility maps; the first \(C\) slot has no gauge. Because \(d_p\iota_p=0\), these are genuine polynomial Noether identities. All entries of \(J_W\) have degree one, and \(J_W^\dagger=-J_W\) for \(T^\dagger(p)=T(-p)^{\mathsf T}\).

At any fixed \(p\ne0\), \(d_p\) gives the second field quotient \(C^\vee\), and its gauge is exactly \(\ker d_p\). The resulting \(W\)-quotient pairing has block form \(\left(\begin{smallmatrix}\kappa(p)&I\\I&0\end{smallmatrix}\right)\), which is nondegenerate even when \(\kappa(p)\) drops rank at a null covector. This is why simply using the charge matrix alone is not equivalent: the undoubled \(\kappa\) contributes 16 unwanted null Euler directions, while the \(J_W\) quotient is nondegenerate. Both forms vanish at zero momentum; no statement on global modes is made.

Add only the odd auxiliary field \(N=A\otimes W\), with independent tensor-factor gauge generators
\[
 G_N=(G_A\otimes I,\ I\otimes G_W),\qquad
 K_N(p)=-H_B(p)\otimes J_W(p).
\]
The graded tensor-product differential supplies the inherited reducibilities and mixed identities between the two factor gauges. It is not asserted to be a complete free resolution over the polynomial ring at the origin; any further relation among the displayed generators affects reducibility, not the field gauge image. \(K_N\) is formally skew-adjoint and annihilates both displayed gauge images. At every nonzero covector the field quotient is the tensor of the two actual quotients and \(K_N\) is nondegenerate on it. This proves zero local Euler kernel modulo gauge, including at null momentum, not merely a check at two sample covectors. The odd quotient addition is \(1{,}320\cdot64=84{,}480\). No product-size matrix is needed in the calculation.

## The missing even AA term is supplied exactly

Keep all existing kinetic and supercharge blocks fixed. Add only a map \(X_x:A\to N\) at constant order and its odd-to-even partner \(Y_x:N\to A\) at first order:
\[
 X_x(a)=a\otimes(x,0),\qquad
 Y_x=I_A\otimes (x,0)^{\mathsf T}J_W(p).
\]
Both arrows preserve the actual gauges. In particular the first sends an even BF gauge into the first factor of \(G_N\), and the second either preserves that first-factor gauge or kills the second-factor gauge. Their action identity is
\[
 H_B Y_x=-X_x^\dagger K_N.
\]
This is a nonfactorizing contribution distinct from the earlier \(V=JL,\ UJ=-M\) mechanism, where \(J\) is the fixed graded BF map. It supplies the **entire previously missing even BF AA translation**:
\[
 Y_xX_y+Y_yX_x=2\kappa(x,y;p) I_A .
\]
No old or top even mixed terms change because the new arrows connect only \(A\) and \(N\).

## Exact obstruction to attaching the odd tensor alone

The same maps fail at the origin in the odd mixed block from the existing companion \(D_9\) to \(N\). With all previously tested arrows fixed, the contribution is
\[
 \bigl(X_a U_{b,0}+X_b U_{a,0}\bigr)\big|_{D_9}.
\]
There is no other new path to that block. On \(D_9\), \(U_{a,0}=-P_a^\sharp\) in the retained graded convention, and \(X_a\) inserts the result into charge slot \(a\). For \((a,b)=(0,0)\), use companion dual bivector \((0,1)\), dual spinor index 17. The output dual bivector is still \((0,1)\); select the old even BF vector-carrier coordinate 0 and the new charge slot 0. In the actual Clifford chart \(\Gamma_0 e_0=-e_{17}\), so the anticommutator has literal coefficient \(+2\). All actual gauge maps and translation vanish at the origin, hence neither derivative corrections nor a gauge lift can remove this constant residual with the stipulated attachment.

There is a separate obstruction to any **odd-only extension that leaves all original arrows and gauges unchanged**: the original odd-to-odd block still factors through exactly the same even fields and cannot change. In particular the already certified odd auxiliary AA residual \(-3\) at the nonzero timelike test survives. Neither argument excludes a changed module with new even intermediates and new shared cross terms. The aggregate parity counts \(1{,}496\mid85{,}440\) are not a full-32 inventory and no coefficient solve was attempted to pad them.

The [exact checker](../scripts/fk/seal_component_bf_tensor_translation_attachment.py) verifies all 5,808 archived half-translation coefficients for both ordered paths, exact timelike and null quotient-rank controls for \(J\), and the literal \(+2\) origin mixed coefficient. [Receipt](../results/component_euler_action_signature_20261129/bf-tensor-translation-attachment-exact.json). The all-momentum no-mode statement and action identities follow from the factorization and actual gauge argument, not from extrapolating the samples.

This closes one declared translation-repair mechanism, not all gauged auxiliaries. No irreducibility or independent frozen F/K claim changes.
