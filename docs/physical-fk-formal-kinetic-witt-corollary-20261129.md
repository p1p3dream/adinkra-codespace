# Origin-invertible differential auxiliary kinetics do not evade the charge-space obstruction

29 November 2026. This extends the [parity-correct kinetic-mixing audit](physical-fk-kinetic-mixing-witt-corollary-20261129.md) beyond constant auxiliary Hessians.

## Precise statement

Keep the original 11D component field spaces and actual ordinary gauge, acting trivially on additional fields. Allow arbitrary momentum-dependent auxiliary Hessians \(H_B(p),H_F(p)\), arbitrary old/new kinetic mixing, and arbitrary charge-linear regular old-to-old and auxiliary supersymmetry arrows. The auxiliary fields are finite, real and free, with no auxiliary gauge or constraints. Assume:

1. The quadratic action has the usual formal adjoint \(T^\dagger(p)=T(-p)^{\mathsf T}\). \(H_B\) is formally self-adjoint and \(H_F\) formally skew-adjoint; **both \(H_B(0)\) and \(H_F(0)\) are invertible**.
2. The formal effective old action after removing the mixing has no lower-degree terms and has the authenticated leading symbols: \(K_B^{\rm eff}=K_{B,2}+O(p^3)\) and \(E^{\rm eff}=E_1+O(p^2)\) in the original old coordinates. Exact equality of the full effective action certainly suffices, but higher effective coefficients are not used.
3. Supersymmetry preserves the action and the actual gauge and closes strictly to the original full 32-charge translation on the gauge quotient. No Euler equations, null restriction or inverse momentum arrow in a construction are allowed.

These assumptions are inconsistent. This is a formal local obstruction at zero momentum and does not assert a polynomial elimination or classify potential propagating modes of a differential auxiliary action.

## 1. A formal gauge-preserving shear

Work over \(\mathbb R[[p_0,\ldots,p_{10}]]\). In either parity write
\[
 \mathcal K=\begin{pmatrix}K_{oo}&\epsilon C^\dagger\\ C&H\end{pmatrix},
 \qquad H^\dagger=\epsilon H,\quad \epsilon=+1\text{ on even fields},\ -1\text{ on odd fields}.
\]
An invertible constant \(H_0\) gives an inverse regular as a formal series: its degree \(n\) part is recursively determined from degree zero, with no division by a momentum coordinate. Use \(S=H^{-1}C\), \(T=\left(\begin{smallmatrix}I&0\\S&I\end{smallmatrix}\right)\). Since \(S^\dagger H=\epsilon C^\dagger\),
\[
 T^{-\dagger}\mathcal K T^{-1}=\operatorname{diag}\bigl(K_{oo}-\epsilon C^\dagger H^{-1}C,H\bigr).
\]
The signs are minus for even and plus for odd. From original gauge invariance \(CG_{\rm old}=0\), hence \(S G_{\rm old}=0\). Thus the actual direct-sum gauge is unchanged by \(T\), and the formally conjugated supercharges \(TQ_xT^{-1}\) satisfy the same closure and action identities. Formal series are used only to derive a contradiction for an assumed construction; this does not propose a polynomial field redefinition or permit a nonlocal transformation in the physical theory.

## 2. The needed jets do not depend on higher kinetic terms

Use the conjugated blocks \(B,F,L,R,M^F,M^B,U,V\) with the same types as in the [projective charge-space proof](physical-fk-real-charge-witt-obstruction-20261129.md). Let \(A_0=H_B(0)\), \(D_0=H_F(0)\). Adjointness gives
\[
 M^F=-H_B^{-1}L^\dagger E^{\rm eff}=O(p),\quad
 M^F_1(e_0)=-A_0^{-1}L_0^{\mathsf T}E_*,
 \qquad
 M^B=H_F^{-1}R^\dagger K_B^{\rm eff}=O(p^2).
\]
Here \(E_*=E_1(e_0)\) and \(K_*=K_{B,2}(e_0)\); they are the authenticated leading forms on the actual timelike quotient. The leading auxiliary action identity is \(A_0 U_0=-V_0^{\mathsf T}D_0\). Neither \(H_B\) nor \(H_F\) is assumed constant.

On the old blocks, \(K_B^{\rm eff}B=-F^\dagger E^{\rm eff}\). At degree one, \(F_0^{\mathsf T}E_1(e_r)=0\) on each coordinate axis. The kernels of the symmetric \(E_1(e_r)\) are the old spinor gauge slots; two distinct slots have zero intersection. Hence \(F_0=0\). The degree-two old adjoint equation along \(p=t e_0\) is \(K_*B_0=F_1(e_0)^{\mathsf T}E_*\). Old bosonic closure at degree one along the same line gives \(B_0F_1(e_0)=\kappa(x)I\) on the old quotient because the new old-boson source is degree at least two. Here \(\kappa(x)=\|x\|^2\) in the actual charge chart. All degree comparisons use the fixed quotient at nonzero \(t\): project first by the timelike coordinate gauge subspaces and compare coefficients afterwards. They do not identify those gauge subspaces with the zero-momentum gauge fiber.

For total parity equality, use the full formal operator along the line. Over \(\mathbb R((t))\) its square on the actual timelike quotient is \(t\kappa(x) I\); for \(x\ne0\) this makes it an invertible odd map. Thus the parity ranks agree. This step does not evaluate an infinite series at \(t=1\), and Laurent inversion is used only on an assumed operator to compare ranks, never to supply an arrow.

## 3. The same nonzero signed class

The earlier Witt reduction uses precisely the constant auxiliary maps and the first-order identities just listed. Both \(M^F_0,M^B_0\) vanish. The odd auxiliary first jet gives exactness there and the constant form \(A_0\) makes the signed bundle class of the even reduced homology a constant class on \(\mathbb{RP}^{31}\). The mixed origin equations, the even first jet, and parity equality then make that homology anti-isometric to the tautological twist of the old \(B_0\)-kernel. The authenticated leading old forms have the same signature differences \(173\) and \(256\), so the forced signed class is \(173-256[\lambda]\). As in the original proof, its reduced part has order 128 and is nonzero. Higher \(H\) or effective old terms cannot change either side of this contradiction.

The [parity-sensitive exact control](../scripts/fk/check_component_formal_kinetic_witt.py) checks two nonconstant Hessians, their left and right inverses through degree four, the formal shears, old gauge preservation, and the leading mixed action jets. A constant-inverse substitution and the wrong odd-sector Schur sign are detected. This small symbolic control tests the algebra, not the existence of unknown transformed component arrows.

A genuine departure must violate at least one stated premise, for example through origin-singular kinetic/gauge data as in the [graded BF test](physical-fk-gauged-bf-graded-origin-20261129.md). Merely adding derivatives to an origin-invertible free auxiliary Hessian does not help. This is not a claim about all momentum-dependent Hessians or independent physical F/K.
