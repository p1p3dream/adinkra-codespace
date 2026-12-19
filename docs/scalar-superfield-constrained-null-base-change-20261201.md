# A scalar-superfield subquotient and its null base-change defect

1 December 2026.

The archived rank-120 construction gives a Lorentz-equivariant sequence on the original scalar superfield, with **constrained gauge parameters**. It is nonzero away from the null cone. Its intrinsic null fibre contains a physical \(44+84\mid128\) submodule, but the incoming-radical obstruction excludes an equivariant quotient onto that submodule. Reducing the equations first instead produces at least **87,031,808** extra dimensions over the generic null residue field. These measure a failure of specialization, not physical propagation.

## The maps

Work in the archived complex Fourier convention over \(R=\mathbb C[p_0,\ldots,p_{10}]\). Put \(q=p^2\) and \(U=R\otimes\Lambda(\theta^1,\ldots,\theta^{32})\). Denote the archived quadratic spinor-derivative scalar by \(\ell\) to distinguish it from \(q\). Let \(A=\Omega_{16}(D)/256\) be the archived primitive Weyl scalar, \(B_4=\prod_{m\in\{1,3,5,7\}}(\ell^2-m^2q)\), and \(B_8(D,p)\) the archived intertwiner \(\operatorname{Sym}^4_0 V\to\Lambda^8\Sigma\) applied to \(\operatorname{STF}(p^4)\), normalized by the saved unit-momentum seed. Use the archived regular \(D\)-action convention.
\[
\begin{aligned}
M_\sigma&=\ell(\ell^2-4q)(\ell^2-16q)(\ell^2-36q)(4095 A+\sigma\,8B_4),\\
N&=\ell^2\prod_{m\in\{1,2,4,5,6,7,8\}}(\ell^2-m^2q)\,(B_8-960q^4),\\
F&=660\,\ell^2\prod_{m\in\{1,2,3,4,5,7,8\}}(\ell^2-m^2 q)
    -135135\,\ell^2(\ell^2-4q)(\ell^2-16q)(\ell^2-64q) A .
\end{aligned}
\]
The definitions and normalizations are those of the [two-constraint archive](adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md), [degree-30 constraint](adynkra-11d-filtered-scalar-degree30-global-graviton-lift-proof-20260913.md), and [normalized rank-120 operator](adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md).

For either sign separately, take
\[
P_\sigma=\ker(M_\sigma,N,F)
 \ \xrightarrow{\ G=i\ }\ U
 \ \xrightarrow{\ C=(M_\sigma,N)\ }\ W=U\oplus U .
\]
The two target copies have the engineering shifts of the two equations, 30 and 48. \(P_\sigma\) is a constrained parameter module with explicit polynomial equations, and \(i\) is inclusion, so \(CG=0\) on the declared parameter domain. This is not an unconstrained parameterization or a list of gauge-for-gauge generators. All three operators are even \(D\)-polynomials, so they commute with the 32 ordinary supercharges. They are Lorentz covariant; no fixed null frame or inverse momentum defines the sequence. If \(L_\sigma=\ker C\), the induced map
\[
H=\ker C/\operatorname{im}G \ \xrightarrow{\ \sim\ }\ I_\sigma=F(L_\sigma)
\]
is an isomorphism onto the **actual** image, not a pointwise replacement. The spectral support of \(F\) is \(|\ell|=6\) at unit nonnull momentum, on which \(M_\sigma,N\) vanish. The [homogeneity and covariance argument](constrained-construction-rank120-dvr-fiber-independent-audit-20260913.md) then gives \(CF=0\) polynomially. \(F^2=115075344384000\,q^8 F\), and \(I_\sigma\) has generic rank \(65,536\cdot120=7,864,320\).

**Three different meanings of irreducibility.** At generic nonnull momentum \(I_\sigma\) is simple for the supertranslations **together with** the complex \(\operatorname{Spin}(10)\) little group: its Clifford multiplicity is one irreducible \(\Lambda^3 V_{10}\). It is not a single simple for the Clifford algebra alone. This does not give a polynomial direct-sum decomposition of \(U\); the [ambient projector theorem](adynkra-11d-local-versus-rational-splitting-20260911.md) excludes an even polynomial-local projector commuting with all charges on \(U\), including derivative-mixing maps. Proper invariant derivative multiples such as \(qU\) or \(q I_\sigma\) have unchanged generic fibres and are not new generic constituents. This constrained subquotient instead has a strictly smaller positive generic rank. It is not the [9,152-relation selected curvature presentation](physical-fk-selected-null-right-charge-presentation-20261119.md), which is annihilated by \(q\) and has zero nonnull generic fibre.

## The discriminating calculation

Localize at the generic prime \((q)\); write \(O=R_{(q)}\) and \(k=O/(q)\), with the flat split extension used in the archive if needed. Bars denote reduction modulo \(q\). Flat localization preserves the displayed kernels and image. There is a charge-equivariant exact sequence
\[
0\longrightarrow H/qH
 \longrightarrow \ker\bar C/\operatorname{im}\bar G
 \xrightarrow{\ \partial\ }(\operatorname{coker} C)[q]
 \longrightarrow 0,\qquad
 \partial([\bar u])=[Cu/q].
\]
Indeed \(\operatorname{im} C\) is free over the DVR and \(L_\sigma/qL_\sigma\) injects into \(U/qU\). If \(Cu=qw\), changing \(u\) by \(qv\) changes \(w\) by \(Cv\); changing \(u\) by an image of \(G\) does not affect \(w\). Conversely \(q[w]=0\) means \(qw=Cu\) for some \(u\). Lifts with \([w]=0\) can be corrected by \(qv\) to lie in \(L_\sigma\). Quotienting these lifts by \(\operatorname{im}\bar G\) gives \(H/qH\). The connecting map has the grading shift of division by \(q\).

The defect is nonzero without a rank solve. At null momentum the archive's \(\bar\ell\) is a sum of products of one radical and one active generator and \(\bar A\) has eight radical legs. In the nilpotent radical ideal \(J\) of the reduced Clifford algebra, \(J^{17}=0\) and \(\bar M_\sigma=\bar\ell^7(4095\bar A+\sigma\,8\bar\ell^8)\) has image in \(J^{15}\bar U\).

In fact \(\bar N=0\). Choose the split boost for which \(p\) has weight \(2\). Charge labels have weights \(\pm1\). Equivariance of the bracket at \(p\) implies it pairs only two weight-\(-1\) labels: the sum of their weights plus \(2\) must be zero. The \(+1\) space is therefore the radical, since the bracket has rank 16. At null \(p\), \(\operatorname{STF}(p^4)=p^4\) has boost weight 8. The equivariant Weyl symbol of \(\bar B_8\) consequently uses eight weight-\(+1\) labels, so \(\bar B_8\in J^8\). Its product with \(\bar\ell^{16}\in J^{16}\) is zero. This gives
\[
 \operatorname{rank}_k\bar C\le \dim J^{15}\bar U
 =2^{16}\bigl({16\choose 15}+{16\choose16}\bigr)=1,114,112 .
\]
The generic rank from the two archived constraints is \(2^{16}(1+1,344)=88,145,920\). Each positive Smith divisor contributes one residue-field dimension to \((\operatorname{coker}C)[q]\), so
\[
\dim_k(\operatorname{coker}C)[q]
 =88,145,920-\operatorname{rank}_k\bar C\ \ge 87,031,808.
\]
This bounds the dimension of the base-change defect, not its elementary-divisor exponents, compact types, Euler modes, or propagating poles. The intrinsic \(H/qH=I_\sigma/qI_\sigma\) has dimension **7,864,320** because \(I_\sigma\subset U_O\) is free over \(O\).

**Which gauge parameters were specialized?** Here (operatorname{im}ar G) is the image of the declared polynomial parameter module (P_sigma) after base change. It is not, by definition, the inclusion of all solutions of the three parameter equations solved anew on the null fibre. If that different convention is intended, its pointwise quotient is exactly
[
 kerar C /(kerar Ccapkerar F)
 cong ar F(kerar C).
]
Thus the bound of 87,031,808 applies to the former comparison. It cannot be used as a lower bound on the latter quotient or as a count of physical states.

## Physical verdict and precise missing map

The [archived physical socle and nonsplitting result](constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md) gives an injection of the physical active simple \(S=(44+84\mid128)\) into \(I_\sigma/qI_\sigma\), but proves \(\operatorname{Hom}_{\mathrm{null\ SUSY},\operatorname{Spin}(9)}(I_\sigma/qI_\sigma,S)=0\). Thus the physical submodule has no equivariant complement in this candidate, and [no further gauge quotient of the same intrinsic fibre](constrained-construction-next-carrier-quotient-no-go-20261031.md) can supply a physical head. Any equivariant map from the larger pointwise middle cohomology to \(S\) must factor through the **constraint-cokernel torsion** in the displayed exact sequence. It would not descend from the intrinsic fibre.

There is a second, distinct base change. The inclusion \(I_\sigma\hookrightarrow U_O\) gives a specialization map \(I_\sigma/qI_\sigma\to\bar U\). Its image lies in the [full pointwise image of \(\bar F\)](adynkra-11d-scalar-120-null-symbol-proof-20260913.md), the top radical layer with active multiplicity \(S^*\), which has no compact invariant line. The physical socle therefore maps to zero under this inclusion and lies in \((U_O/I_\sigma)[q]\), not in the extra constraint classes counted above. Neither hidden class supplies a kinetic crossing by itself.

For a repair **within the scalar-source framework**, the missing object is a regular Lorentz- and charge-equivariant constraint to a specified target, \(T:U\to W'\), that changes the integral scalar/incoming odd-\(16\) block of \(F(L_\sigma\cap\ker T)\) while retaining a physical scalar class. If its maps on the scalar line and both relevant odd-\(16\) channels remain isomorphisms on the intrinsic null fibre, the incoming obstruction transfers unchanged. This is a necessary test, not an existence claim. Extracting an on-shell submodule or changing the fibre by base change is not that intertwiner. No additional rank scan is needed for the present candidate.
