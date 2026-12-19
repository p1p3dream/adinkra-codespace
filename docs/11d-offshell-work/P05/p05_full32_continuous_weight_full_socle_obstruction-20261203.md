# All common radical-null lines in the continuous-weight module

**Result.** In the \(D=M_t\) module the common radical-null vectors are exactly the upper vacuum plus the forced lower one-form and an independent lower vacuum. The two-word boundary condition has a sharp, pair-independent integrability test. Some invariant even vectors with nonzero upper part pass it, but **none** can be the sole reduced kernel of the specified oppositely matched, closed-range central Ward kinetic. The obstruction now uses three auxiliary contraction blocks; the shorter two-block proof for a pure lower vacuum does not apply unchanged.

## 1. Classification, including the invariant even sector

Let \(U\) be the Euclidean 16-dimensional radical-label space, \(G=\mathrm{Cl}(U)\) its regular Clifford module, \(\Gamma\) Clifford word parity, and \(E=\Lambda U\) the independent exterior factor. Use the two original \(r\)-slots, with coefficients in \(L^2((0,1),dt;G\otimes E)\). For an orthonormal basis \(e_i\) of \(U\), the charges at zero are
\[
 q_i(x,y)=(D\Gamma\iota_i x,\ \gamma_i x+D\Gamma\iota_i y).
\]
Since \(D\) is injective, all upper equations force \(x\) to have exterior degree zero. The lower equations force \(\iota_i y=-t^{-1}\Gamma\gamma_i x\). Their right sides have degree zero, so the degree-two and higher parts of \(y\) vanish: a form killed by all contractions lies in degree zero. Conversely the resulting coefficients solve every charge equation:
\[
 x/t\in L^2((0,1);G),\qquad y_0\in L^2((0,1);G),\qquad
 y=y_0-\sum_{i=1}^{16}e_i\wedge (t^{-1}\Gamma\gamma_i x).
\]
The weighted condition is necessary as well as sufficient, since each \(\Gamma\gamma_i\) is orthogonal. The formula is equivariant under simultaneous Spin(9) on \(G\) and \(E\). Thus the invariant even sector has both coefficients \(x,y_0\) in the even Spin(9)-fixed part of \(G\); the displayed lower one-form then has odd Clifford parity and even total parity.

For completeness this fixed coefficient space has three real lines, in Clifford word degrees \(0,8,16\). One exact weight count uses \(G\cong\Lambda U\) equivariantly. In doubled coordinates the sixteen spin weights of \(U\) are \((\pm1,\pm1,\pm1,\pm1)\) (the four independent commuting spin-plane rotations). Let \(m_j(a)\) be the coefficient of \(z^j X^a\) in the product of \(1+zX^\mu\) over these sixteen weights. For \(B_4\), twice the half-sum of positive roots is \(\rho=(7,5,3,1)\). The invariant multiplicity in word degree \(j\) is
\[
 \sum_{s\in W(B_4)}\det(s)\,m_j(\rho-s\rho),
\]
by multiplying by the Weyl alternant and extracting the coefficient at \(\rho\). The exact subset-weight recurrence and signed permutations give \((1,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,1)\) in degrees 0 through 16. The real fixed dimensions agree with their complexifications.

## 2. Exact two-word boundary for every orthonormal pair

Use the bounded \(q_v\)-chart \((a,d)\mapsto(a,0)+q_v(d,0)\) for a unit real \(v\), as in the [lower-vacuum calculation](p05_full32_continuous_weight_vacuum_obstruction-20261203.md). Any common null vector is \((0,\beta)\) in this chart, where \(\beta=\gamma_v y\). In particular \(\beta\) has exterior degrees zero and one. For \(w\perp v\) put
\[
 T_w=\gamma_v\gamma_w,\quad
 L_w=\Gamma(\iota_w-\iota_vT_w),\quad
 B_w=D L_w,\quad H_w=\Gamma\varepsilon_w .
\]
Here \(\varepsilon_w\) is wedge multiplication. In this chart \(q_vq_w(a,d)=(0,B_w a)\), and \(L_w\beta=0\) by common nullity and injectivity of \(D\). The bounded homotopies obey \(L_i H_j+H_j L_i=\langle i,j\rangle I\) for \(i,j\perp v\), by the exterior contraction and wedge identities. Hence any such \(\beta\) is in \(\overline{\operatorname{im} B_w}\): on every cutoff \(t\ge\epsilon>0\), an exact preimage is \(t^{-1}H_w\beta\) cut off to the same interval. It is in the actual range if and only if \(\beta/t\in L^2\). Necessity follows by dividing a prospective output \(D L_w a\) by \(t\); sufficiency uses the same homotopy without cutoff.

Orthogonality of lower exterior degrees and of the sixteen one-form slots gives
\[
 \|\beta/t\|^2=\|y_0/t\|^2+16\|x/t^2\|^2
\]
with extended values and the Hilbert basis of the regular Clifford module. Thus **every** orthonormal two-charge word has the same verdict:
* always in the closure;
* in the actual image exactly when both \(y_0/t\) and \(x/t^2\) are square-integrable.

In particular \(x(t)=t\,1_G,\ y_0=0\) is an invariant even example with \(x\ne0\) passing the required nonimage boundary for all pairs. The equally invariant \(x(t)=t^2\,1_G,\ y_0=0\) instead lies in all actual images. A singular \(y_0/t\) can independently put a vector outside the image; it need not be set to zero.

## 3. Matched central kinetic: three blocks force a second kernel

Use the actual pulled-back opposite Ward dual. In the \(q_v\)-adapted target chart the lower shift is the same as on the source, \(T'_w=T_w^\top\) and \(B'_w=i B_w^\top\Pi^\top\), where \(\Pi\) is the total parity of one original slot. Transposes are continuous linear transposes. If the only reduced kernel is \(b=(0,\beta)\) and the matched range is closed, that range is exactly the target pairs \((a,d)\) with \(a(\beta)=0\). The upper covector in this chart is the covector on the lower source slot. Ward for \(q_v\) and projection of this range yield
\[
 K=\begin{pmatrix}A&0\\C&A\end{pmatrix},\qquad
 A\beta=0,\qquad
 \operatorname{im} A=\operatorname{Ann}(\beta).
\]
The remaining exact central Ward equations are
\[
 A B_w=B'_w A,\qquad
 A T_w-T'_w A=-B'_w C-C B_w .
\]
Since \(B_w\beta=0\), the second equation says \(B'_w C\beta=-A T_w\beta\). With the forced lower one-form retained, \(B_u T_w\beta\) need not vanish. For orthogonal \(u,w\in v^\perp\) it is \([T_w,T_u]x\), generally nonzero. But \(T_w\) preserves exterior degree and each \(B_i\) lowers it by one. Thus \(B_k B_u T_w\beta=0\) for any further \(k\perp v\). Applying the two exact first Ward equations gives
\[
 B'_k B'_u B'_w C\beta=-A B_k B_u T_w\beta=0 .
\]
The parity signs give \(B'_k B'_u B'_w=i(B_w B_u B_k)^\top\Pi^\top\). Since \(\Pi\) preserves the range of the reversed product (it anticommutes with that odd product), \(C\beta\) annihilates this range and its closure.

Choose three distinct orthonormal \(k,u,w\in v^\perp\). Write \(\beta_\epsilon=\mathbf 1_{[\epsilon,1)}\beta\). The preimage
\[
 t^{-3} H_k H_u H_w\,\beta_\epsilon
\]
is square-integrable and \(B_w B_u B_k\) sends it exactly to \(\beta_\epsilon\). This follows by contracting the three homotopies in reverse order, using \(L_i\beta_\epsilon=0\) and the orthogonal anticommutators. Cutoff convergence gives \(\beta\in\overline{\operatorname{im}(B_w B_u B_k)}\) and therefore \((C\beta)(\beta)=0\). By the exact upper range formula there is \(\eta\) with \(A\eta=-C\beta\). Then \(K(\beta,\eta)=0\) is independent of \((0,\beta)\).

This excludes a one-line reduced kernel for **every nonzero common-null vector** with the stated matched annihilator, including the entire invariant even \(x\ne0\) branch and arbitrary \(y_0\). With the original active factor restored, the extra reduced direction supplies a second active simple, not the desired sole \(128\mid128\). Neither compactness nor locality of \(K\) was assumed; there is no conclusion about unmatched ranges, nonclosed kinetics, or a different charge module.
