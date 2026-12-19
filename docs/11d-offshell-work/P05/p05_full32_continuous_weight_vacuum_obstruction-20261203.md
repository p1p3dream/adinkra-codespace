# The continuous-weight vacuum fails the central Ward test

**Result.** Replacing the discrete weights by \(D=M_t\) on \(L^2((0,1),dt)\) does not realize the proposed vacuum as the sole kernel of a bounded, matched central kinetic with closed Fredholm range. This is not a compact perturbation or a low-tail index argument. Two exact Ward identities force a second kernel direction, even when the kinetic mixes the entire interval nonlocally.

Use the finite internal slots, source grading and pulled-back opposite phase of the [discrete calculation](p05_full32_nonclosed_vacuum_kinetic_obstruction-20261203.md). Work at \(\delta=0\) in its positive-chirality active corner. The proposed reduced kernel is \(b(t)=f(t)\,1_{\mathrm{Cl}}\otimes e_2\otimes1_\Lambda\). Both the constant profile \(f=1\) and the linear profile \(f(t)=t\) are covered. Opposite matching and formal exchange say that the reduced kinetic has range exactly the annihilator of the transported \(b\) if its range is closed and this is its only kernel. In particular, the cokernel functional is the transported vacuum itself, not a free parameter.

## 1. Exact coordinate identities, without compactness

Fix a real unit radical direction \(v\). On the two original \(r\)-slots, use the source chart \((x,y)\mapsto(x,0)+q_v(y,0)\). This is a bounded unit because the lower diagonal block is \(\gamma_v\). The pulled-back dual chart is \((a,d)\mapsto(-i\Pi^\top d,a)\) on source-chart covectors. Here \(\Pi\) is Clifford word parity times exterior parity in one slot, and \({}^\top\) is continuous linear transpose, not Hermitian adjoint. In the two charts \(q_v\) and its induced dual both act by the lower shift. For \(w\perp v\), the central charge is
\[
 q_w=\begin{pmatrix}B_w&0\\ T_w&-B_w\end{pmatrix},
 \qquad B_w=D\Gamma(\iota_w-\iota_vT_w),\qquad T_w=\gamma_v\gamma_w .
\]
The induced target charge has the same block shape, with \(B'_w=i B_w^\top\Pi^\top\) and \(T'_w=T_w^\top\), as follows from the actual reduced dual charge \(i(\Pi q_w)^\top\). Therefore
\[
 B'_uB'_w=(B_w B_u)^\top
\]
for \(u,w\perp v\). The minus sign from the two factors of \(i\) cancels the sign from moving parity past the odd block. No assertion that \(B_w\) is compact is made: \(M_t\) is not compact on this nonatomic space.

The vacuum becomes \((0,\beta)\), with \(\beta(t)=f(t)\,\gamma_v(1_{\rm Cl})\otimes1_\Lambda\). If the reduced central kinetic had this exact kernel, its matched closed range in target-chart variables would be
\[
 \{(a,d): a(\beta)=0\}.
\]
This follows because the first target-chart coordinate is precisely the covector on the lower source-chart slot. Ward for \(q_v\) forces
\[
 K=\begin{pmatrix}A&0\\C&A\end{pmatrix},
 \qquad A\beta=0,\qquad
 \operatorname{im} A=\{a:a(\beta)=0\}.
\]
For the range equality, project the specified range of \(K\) onto its upper coordinate; no Fredholm assertion about \(A\) is needed.

## 2. The exact equations force a second kernel vector

Ward for \(q_w\) gives \(A B_w=B'_w A\) and
\[
 A T_w-T'_w A=- B'_w C-C B_w .
\]
Since \(\beta\) and \(T_w\beta\) have exterior degree zero, \(B_w\beta=0\) and \(B_uT_w\beta=0\). Apply the second Ward equation to \(\beta\), then apply \(B'_u\) and use the first one:
\[
 B'_uB'_w C\beta=-B'_u A T_w\beta=-A B_u T_w\beta=0 .
\]
Thus \(C\beta\) annihilates the actual range of \(B_w B_u\), and by continuity its closure.

Choose orthogonal real unit \(u,w\in v^\perp\). On the exterior subspace with no \(v\)-occupation, \(B_i=D\Gamma\iota_i\) for \(i=u,w\), so \(B_w B_u=D^2\iota_w\iota_u\) there. For \(0<\epsilon<1\), a square-integrable preimage of \(\mathbf 1_{[\epsilon,1)}\beta\) is
\[
 \mathbf 1_{[\epsilon,1)}(t)\,t^{-2} f(t)\,\gamma_v(1_{\rm Cl})\otimes(u\wedge w).
\]
The truncated outputs converge in the Hilbert norm. Hence \(\beta\in\overline{\operatorname{im}(B_wB_u)}\) and \((C\beta)(\beta)=0\). The exact range formula above gives \(y\) with \(Ay=-C\beta\), so \(K(\beta,y)=0\). This is linearly independent of the proposed kernel \((0,\beta)\), because it has a nonzero upper source-chart coordinate.

The necessary conditions exposed by this proof are local to the **internal charge structure**, not to the weight variable: an even lone kernel in the lower \(q_v\)-slot cannot have an upper coefficient \(\beta\) with \(B_w\beta=B_u T_w\beta=0\) and \(\beta\in\overline{\operatorname{im}(B_wB_u)}\) under the same opposite matching. In the displayed continuous module the proof also works for any nonzero lower-slot vacuum profile with values in the exterior degree-zero space. The same cutoff division by \(t^2\) works with Clifford-valued coefficients. It is not a theorem for unrelated nonclosed-word modules, unmatched source pairings or kinetics whose actual range is not closed.
