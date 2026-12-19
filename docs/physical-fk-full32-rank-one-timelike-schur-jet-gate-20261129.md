# The rank-one timelike lattice cannot recover the old effective action from one definite valise

29 November 2026.

The rank-one lattice change gives a legitimate polynomial Clifford action on the timelike line. Its exact action test is stronger than the endpoint signature check: from a **single definite real uniform valise**, neither authenticated old effective leading kinetic can survive a meromorphic coordinate change and stationary Schur elimination. The obstruction includes singular auxiliary elimination when it is defined, and it is about the original retained old coordinates. It does not replace the positive [changed two-copy polynomial line](physical-fk-full32-polynomial-timelike-line-20261129.md).

## Literal rank-one scaffold and formal action

Work on \(p=t e_0\), initially over \(\mathbb R[t]\), and allow the field computations in the real rational field or its formal Laurent completion \(\mathbb R((t))\). Let \(B_a,F_a\) be a single real minimal Clifford valise on the line, with standard maps \(B_a,tF_a\). Use a common invariant symmetric form whose two parity blocks \(G_B,G_F\) are definite up to overall sign. For the one-copy uniform real scaffold this definiteness is forced: compare with the positive signed-permutation form and use the scalar commutant of the irreducible real Clifford action. The unshifted formal kinetic is \(t^2G_B\mid tG_F\).

For a rank-one even projector \(P\), put \(A=I-P\), \(D_B(t)=A+tP\). Then
\[
 B_a^{\rm lat}(t)=D_B(t)B_a,\qquad
 F_a^{\rm lat}(t)=F_a(tA+P).
\]
Since \(D_B(t)(tA+P)=(tA+P)D_B(t)=tI\), every polarized Clifford product is exactly the required one. This is a polynomial **charge** result over the whole line.

The even kinetic is pulled back by the inverse lattice frame with the formal adjoint:
\[
\begin{aligned}
 K_B^{\rm lat}(t)
 &=D_B(-t)^{-\mathsf T}\,t^2G_B\,D_B(t)^{-1}\\
 &=t^2 A^{\mathsf T}G_B A
 +t(A^{\mathsf T}G_BP-P^{\mathsf T}G_BA)
 -P^{\mathsf T}G_BP .
\end{aligned}
\]
The odd kinetic remains \(tG_F\). The rank-one constant term is negative when \(G_B\) is positive. This term can make an endpoint indefinite while the retained old block of the **effective action near the origin** still fails. If there is another frame \(U(t)\), its transformation law is likewise \(U(-t)^{-\mathsf T}K^{\rm lat}(t)U(t)^{-1}\). Neither inverse is a local field redefinition unless all required polynomial or regularity tests are separately met. The proof below allows this larger Laurent comparison category and excludes it already at the effective-action level.

## Elimination in the actual retained coordinates

Fix the old quotient coordinates at nonzero \(t\), not an independent old subspace chosen separately at each endpoint. Denote the raw field variables in one parity by \((x_{\rm old},x_{\rm aux})\) after any allowed quotient chart and any further coordinate change. If the auxiliary stationarity equations are solvable for every retained \(x_{\rm old}\), choose a meromorphic linear solution \(x_{\rm aux}=Z(t)x_{\rm old}\). This includes an auxiliary Hessian singular at zero, or generically singular with a consistent stationary choice. If stationarity is not solvable for each old input, there is no effective action of the advertised type and this comparison is not applicable.

The formal Schur symbol is the pullback of the full kinetic along \(\binom{I}{Z(t)}\). This is true also in the consistent singular case: the lower block of \(K(t)\binom I Z\) vanishes by stationarity, so left multiplication by \(\bigl(I,Z(-t)^{\mathsf T}\bigr)\) gives exactly the old effective row. In particular the actual retained old inputs have not been rescaled or chosen anew.

Combining the stationary lift, the coordinate change and the inverse lattice inclusion gives one Laurent matrix \(\Phi_\bullet(t)\) into the original uniform valise in each parity. For the even lattice and any further inverse frame \(V_B=U_B^{-1}\), this matrix is \(D_B(t)^{-1}V_B(t)\binom I{Z_B(t)}\); for the odd frame it is \(V_F(t)\binom I{Z_F(t)}\). Consequently
\[
 \widehat K_B(t)=t^2\Phi_B(-t)^{\mathsf T}G_B\Phi_B(t),\qquad
 \widehat K_F(t)=t\,\Phi_F(-t)^{\mathsf T}G_F\Phi_F(t).
\]
The statement permits poles in the separate frame and stationary lift. What matters is their **composite** in the real definite valise.

## The old leading jets are impossible in this class

For any real nonzero Laurent matrix \(\Phi(t)=t^m L+\cdots\) with \(L\ne0\) and definite \(G\), the leading coefficient of \(\Phi(-t)^{\mathsf T}G\Phi(t)\) is
\[
 t^{2m}(-1)^m L^{\mathsf T}G L .
\]
It cannot cancel: choose a retained column on which \(L\) is nonzero and use definiteness of \(G\). It is semidefinite up to overall sign. If the normalized effective old symbol is regular and has a nonzero constant term, its Laurent order forces \(m=0\); the required leading form is then \(L^{\mathsf T}GL\), also semidefinite. Even a common real scalar Laurent factor in front of the uniform form would only change the leading order and overall sign, not this semidefinite conclusion.

Apply this separately to \(\widehat K_B/t^2\) and \(\widehat K_F/t\). The authenticated old leading kinetic forms on the timelike quotient have inertias
\[
 (174,1,0)\quad\text{and}\quad(288,32,0)
\]
respectively. Both are nondegenerate and indefinite. Neither is a possible leading form from the single definite real valise in this class. In particular a rank-one determinant repair, an endpoint-matching rational shear, or a singular auxiliary elimination cannot rescue these **effective old jets**. If the old quotient is stipulated by gauge, this result only assumes it is actually retained in the stationary action in its original coordinates. It does not construct or trivialize a new gauge image.

For a compact sign check, \(G=I_2\) and a coordinate rank-one projector give \(K^{\rm lat}=\operatorname{diag}(t^2,-1)\), indefinite at \(t=1\). A formal rescaling of the second direction by \(t\) pulls its \(-1\) back to \(+t^2\), because the left evaluation is at \(-t\). In the [exact control](../results/component_euler_action_signature_20261129/full32-rank-one-timelike-schur-gate-exact.json) a nonorthogonal projector checks the odd-in-\(t\) cross term, and a separate mixed meromorphic frame gives an auxiliary block of order four with effective Schur symbol \((t^2-1)/2\). The latter is solvable nonshell but fails the old leading order, illustrating why checking endpoint forms does not verify effective jets.

This excludes neither indefinite multiple-copy bases, such as the already constructed two-copy timelike line, nor genuinely different nonuniform kinetic operators that are not formal pullbacks of a common definite form. It also does not exclude complex bilinear changes of basis: the definite real leading-matrix argument then no longer applies. The result is confined to the timelike line and says nothing about a successful Lorentz lift, actual null nonpropagation, or a full old-field completion.
