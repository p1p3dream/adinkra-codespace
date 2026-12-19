# Closed radical-word images obstruct the infinite Fredholm simple crossing

**Result.** On the unramified null trait, a bounded analytic, strictly 32-charge, oppositely matched Ward kinetic cannot have exactly the ordinary \(128\mid128\) simple zeros if the relevant two-radical word has closed range. This requires neither a perfect Ward reference nor an isolated spectral cluster. After active extraction the word restriction has Fredholm index \(+1\) or \(-1\) by the analytic link, whereas matched transposition forces index zero. The obstruction assumes actual opposite transport of the completed gauge quotients and actual kinetic, not just an abstract match of the two physical wave inventories.

## 1. Analytic germs and active extraction

Use fixed Hilbert spaces \(X_+,X_-\) for the Hausdorff actual gauge quotients at opposite momenta and their continuous linear duals. Charges, transport and kinetics are bounded norm-holomorphic in the common parameter \(\delta\). Real analytic data can be complexified, keeping the real structure. At \(\delta=0\) require \(K_+\colon X_+\to X_-'\) Fredholm with 256-dimensional kernel and cokernel, with normal crossing
\[
 \ker K_+(0)\ \xrightarrow{\ K_+'(0)\ }\ X_-'/\operatorname{im}K_+(0)
\]
an isomorphism. This is the exact simple-zero hypothesis, not a condition on a compressed source residue. Choosing closed kernel and range complements gives an invertible large block at zero. Norm-holomorphic Schur elimination leaves a finite block \(\delta M(\delta)\) with \(M(0)\) invertible. Thus \(K_+\) is injective on analytic germs, and its germ cokernel is killed by \(\delta\), of dimension 256 over the residue field. In particular a Riesz projection for a reference-identified kinetic is not used.

The sixteen nondegenerate active charges can be normalized on the trait, and their bounded matrix units are polynomial in those charges in a split active frame. The image of \(e_{11}(\delta)\) is locally trivial: \(e_{11}(\delta)e_{11}(0)+(1-e_{11}(\delta))(1-e_{11}(0))\) is a norm-holomorphic unit near zero. The other \(e_{j1}\) then identify the full module with its 256-dimensional active factor tensored with a fixed Hilbert multiplicity. Use the induced dual charges on the target, so the *same* active matrix-unit algebra is intertwined by \(K_+\). In the two trivializations \(K_+\) is the identity on the active factor tensored with the multiplicity operator. Finite direct-sum decomposition proves Fredholmness and divides kernel, cokernel and restricted indices by 256, without taking an infinite determinant. The active chirality factor converts each anticommuting radical charge into a multiplicity operator; the even product is unchanged on the active factor. The reduced germ image \(L=K_+\mathcal X\) is therefore a stable elementary submodule of the target germ module \(V\), with \(V/L\) of dimension one killed by \(\delta\).

There is no need to assume a free module of finite rank, or to reparameterize by a branched coordinate. If \(u=q_v\) coordinates are desired, \(q_v(\delta)^2=\delta\) implies \(q_0^2=0\) and \(q_0q_1+q_1q_0=I\) for its first two coefficients. Thus \(\ker q_0=\operatorname{im}q_0\) is closed. For a Hilbert complement \(E\) to the kernel the map \((x,y)\mapsto x+q_v(\delta)y\), from \(E\oplus E\), is an analytic unit near zero. The matrix of \(q_v\) there is \(\left(\begin{smallmatrix}0&\delta\\1&0\end{smallmatrix}\right)\); \(f(\delta)+u g(\delta)\) and its inverse even/odd splitting identify the associated convergent \(u\)-germs. The word proof below works directly over \(\delta\).

## 2. Exact index of the word restriction

Use a real orthonormal radical pair \(v,w\), with \(q_v^2=q_w^2=\delta\) and anticommuting. On the opposite-dual target the induced sign of the square is again \(+\delta\). Put \(W=q_vq_w\). On localized analytic germs \(I=W/\delta\) satisfies \(I^2=-1\). For a charge-stable germ module \(M\) such as \(L\) or \(V\), set
\[
 H(M)=M+IM=p_+M\oplus p_-M,\qquad p_\pm=(1\mp iI)/2 .
\]
The displayed equality is algebraic in the meromorphic germ module (at most a simple denominator is introduced); it asserts no closed-image property. Since \(\delta H(M)=\delta M+WM\), multiplication by \(\delta\) identifies \(H(M)/M\) with \(\operatorname{im}(W\text{ on }M/\delta M)\). This is the **actual** range, not its closure. For \(M=L\), its special fibre is the reduced source Hilbert space via the analytic module isomorphism \(K_+\colon\mathcal X\to L\); it is not the image of \(L\) in \(V/\delta V\). The map on the word ranges is precisely the bounded restriction \(A=K_+(0)|_{\operatorname{im}W_{\rm src}}\).

The two inclusions \(L\subset V\), \(H(L)\subset H(V)\) give
\[
 0\longrightarrow\ker A\longrightarrow V/L\longrightarrow
 H(V)/H(L)\longrightarrow\operatorname{coker}_{\rm alg} A\longrightarrow0.
\]
Each \(p_\pm V/p_\pm L\) is a quotient of \(V/L\), hence has dimension at most one. For real data use conjugation; alternatively, over the complexes use a compact element preserving both lattices and fixing \(v\) while reversing \(w\). It exchanges the two summands. In the archived Spin(9) frame the four-transverse-gamma involution has radical eigenspaces \(8,8\), and supplies the required pair and exchange. This compact action preserves the active algebra and its chirality; it induces the compact action after active extraction, with the action on the multiplicity equivalently defined by removing an implementer on the active simple. Thus \(\dim H(V)/H(L)=0\) or 2. In the source-to-target direction the algebraic index is \(+1\) or \(-1\), respectively.

If the source and target word ranges are closed, \(A\) is a Fredholm map between them with that index. Its range is closed: the sum of the closed source word range and the finite-dimensional kernel of \(K_+(0)\) is closed, and \(K_+(0)\) is an isomorphism from its kernel quotient to its closed range. Only the two-charge word requires this hypothesis; individual \(q_v(0)\) have closed range by the coefficient identity above. Under matched opposite transport it suffices to assume closed range of the selected word at either physical sign, since \(W_-G\) is a nonzero multiple of \(GW_+\), and the continuous transpose also has closed range in Hilbert space.

## 3. Exact transpose sign and the contradiction

Restore the active factor in this paragraph and write \(W_\pm=Q_{\pm,v}Q_{\pm,w}\). In the archived Ward convention \(K_+Q_{+,a}=(P_-Q_{-,a})^tK_+\). Moving the two parity factors past the odd charges gives one minus sign, and reversing the two orthogonal generators gives a second. Therefore
\[
 K_+W_+=W_-^t K_+ .
\]
Define \(F_+=K_+(0)W_+(0)\), \(F_-=K_-(0)W_-(0)\). These descend to opposite pairings on \(Y_\pm=X_\pm/\ker W_\pm(0)\). With closed word images one has \(\operatorname{im}W_-^t=\operatorname{Ann}(\ker W_-)=Y_-'\), and \(W_+\) is a bounded isomorphism \(Y_+\to\operatorname{im}W_+\). Therefore \(F_+\colon Y_+\to Y_-'\) has the index of the word restriction, namely \(+256\) or \(-256\).

Write \(G:X_+\to X_-\) and \(H:X_-\to X_+\) for the actual two directions of the same opposite spin transport and their induced quotient maps. The formal opposite exchange is \(F_-=P_+^t F_+^t\), since \(K_-=P_+^t K_+^t\) and the word is even. Covariance is \(K_+=H^tK_-G\). In the pinned spin lift the fixed radical labels pick up \(+i\) from the inverse transport, so \(W_-G=-GW_+\). It follows that \(H^tF_-G=-F_+\). With the spin square \(HG=P_+\), the actual transported form is **skew** on the entire word quotient:
\[
 (G^t F_+)^t=G^t H^t F_-G=-G^tF_+ .
\]
No Hermitian adjoint is used. If only matched transport is given up to a nonzero word phase, the index-zero argument still works without the spin-square identity: covariance gives equal indices of \(F_\pm\), while formal transposition gives opposite indices, since the Hilbert quotients are reflexive. Either argument contradicts the nonzero index from the elementary link. No inference is made for a full crossing with extra finite factors, an unmatched kinetic, or an observable-only source space.

## 4. If the word range is not closed

The exact sequence of germs still gives an algebraic index, not a Fredholm map between completed word spaces. Its algebraic cokernel can be computed without claiming that the continuous transpose reaches the full annihilator of the kernel. By Ward, \(\operatorname{coker}_{\rm alg} A\) is
\[
 X_-'/(\ker W_-^t+\operatorname{im}K_+(0)),
\]
because \(W_-^t\) is onto its own range by definition. The sum in the denominator is closed, since \(\operatorname{im}K_+(0)\) is closed of finite codimension. Its annihilator is \(\ker K_-(0)\cap\overline{\operatorname{im}W_-(0)}\). The kernel of \(A\) is the intersection with the actual source word range. Consequently under opposite transport the algebraic index is
\[
 \dim(\ker K_+(0)\cap\operatorname{im}W_+(0))
 -\dim(\ker K_+(0)\cap\overline{\operatorname{im}W_+(0)}).
\]
In the one-simple setting it must therefore be \(-256\). The whole kernel lies in the closure of the selected word range, and its intersection with the actual word image is zero. This is a necessary boundary condition, not a construction or a proof of a contradiction with nonclosed ranges. One cannot drop the closed-range hypothesis just by invoking strict anticommutation.

The compact exchange and the real two-generator rank controls are bound by the [elementary-link receipt](p05_full32_oblique_elementary_link-20261203.json). No shift, gauge, or solver jobs were rerun.
