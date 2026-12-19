# The two-form carrier fails the common degree-one Euler gate

29 November 2026. This is the \(1/9\)-form BF test with the real nontrivial carrier \(W=\Lambda^2 V\), dimension 55, and its dual. It keeps the old arrows fixed, the actual old and auxiliary gauges independent, and the BF kinetic separate from old fields. Transformations are real polynomial and Lorentz equivariant. No bound on their higher momentum degrees is used.

For nonzero \(p\) the BF proof already gives a perfect kinetic pairing on the auxiliary gauge quotient, tensored with this carrier. There are no added propagating modes, including at nonzero null momentum. The first old-fermion Euler gate, not the auxiliary mode count, is the test here.

## Constant return and actual charge chart

Constant gauge preservation of a one-form return forces \(P_x=\operatorname{id}_{V^*}\otimes\Phi_x\), since each axis and every two-axis sum must map its vector gauge into the corresponding old spinor gauge. The nine-form constant return vanishes because each nine-form basis element lies in gauge along more than one axis. Covariance makes the possible \(\Phi\) a multiple of \(\Phi_x(w)=c(w)x\), Clifford multiplication by a bivector. Its multiplicity is one, from the exterior-square summand of the spinor endomorphism algebra.

The checker uses the actual primal charge coordinates of the archived FB: the timelike, spatial \((1,1)\) metric coefficient of stored FB6 is \(-3\Gamma^0\Gamma^1 e_a\) in old vector slot 1 for charge \(a\), checked on all 1,024 spinor entries. Replacing that charge coordinate by the corresponding entry of an untransported dual basis is not an equivalent test. Each of the 32 coordinate charges gives exact \(\operatorname{rank}\Phi_a=25\) in the actual chart. The required \(J9_{ab}\) also vanishes on \(N_{ab}\times N_{ab}\), where \(N_{ab}=\ker P_a^{\mathsf T}\cap\ker P_b^{\mathsf T}\) on the old timelike quotient: 560,000 cells pass. The restriction to the two separate kernels, one on either side, is not required. These tests do not establish a common degree-one return.

## Completeness for the degree-one return relevant to the Euler gate

Use volume-dual coordinates so the maps into the nine-form field and its gauge are consecutive contractions \(\iota_p\) on bivectors and trivectors. Write the nine-form part of the linear return as \(L_1(p)\). Its condition modulo actual old gauge is \(L_1 G_C=G_\psi A\) for a homogeneous linear \(A(p)\), where \(G_C=\iota_p:\Lambda^3 V\otimes W^\vee\to\Lambda^2 V\otimes W^\vee\). Multiplication by the reducibility operator gives \(A\iota_p=0\), since \(G_\psi\) is injective as a polynomial module map. The transpose sequence is the wedge-\(p\) Koszul sequence. Exactness and homogeneity give \(A=A_0G_C\) with \(A_0\) constant. Subtract \(G_\psi A_0\) from \(L_1\); the resulting first-order map annihilates \(G_C\) exactly, so the next Koszul step gives \(L_1-G_\psi A_0=T D\) with \(T\) constant. These factors are unique even modulo gauge: if \(T D=G_\psi A_0\), test a basis bivector \(ij\) and compare the coefficient of \(p_k\) for \(k\notin\{i,j\}\). This forces \(A_0(ij)=0\), then the contraction coefficients force \(T=0\). Thus an equivariant original return has an equivariant constant \(T\). The removed term is gauge-valued and its formal adjoint times \(E\) is zero.

On the fixed nonzero timelike quotients the BF form is \(t H_*\) along \(p=t e_0\), with \(H_*\) invertible and off-diagonal. Only the nine-form part of the linear return contributes to the first-order old-fermion correction, because the constant return uses only the one-form field. The action fixes the partner jets there. Accounting for both \(L_0M_1\) and \(L_1M_0\), the charge-polarized coefficient after removing \(E_*\) is, up to overall scalar normalization,
\[
 P_aT_b^{\mathsf T}+T_aP_b^{\mathsf T}
   +P_bT_a^{\mathsf T}+T_bP_a^{\mathsf T}.
\]
If the common constant scale of \(P\) is zero, the Euler gate fails immediately; otherwise its scale can be absorbed in \(T\). No ansatz on the irrelevant one-form linear return or higher jets is needed.

Equivalently, the actual gauge and the constant-Hom injectivity argument using all coordinate \(E(p)\) from the [component ledger](physical-fk-component-euler-action-bridge-20261129.md) force this four-path map to equal \(J9_{ab}/54\) on the full 352-dimensional coefficient space when all-momentum OO holds. The following six timelike quotient cells are already an inconsistent subsystem of that full requirement.

For \(T\), let \(u,v\) be the output test and input vectors and use the Lorentz metric to identify the dual carrier with a bivector \(w\). The five coefficient structures are
\[
 \langle u,v\rangle c(w),\quad c(u\wedge\iota_v w),\quad
 c(v\wedge\iota_u w),\quad w^\flat(u,v)I,\quad c(u\wedge v\wedge w).
\]
The independent complexified type-\(B_5\) character bound on \(V^{\otimes2}\otimes\Lambda^2 V\) paired with the spinor endomorphism algebra gives multiplicities \((1,0,3,0,1,0)\) in Clifford grades \(0,\ldots,5\). Thus the bound is five, and the nonzero five-row minor below verifies independence of the displayed maps. No additional real-equivariant maps can exceed this complex upper bound.

## Exact cross-charge contradiction

Use these six cells \((a,b,\mathrm{out},\mathrm{in})\) on the actual \(p=e_0\) old fermion quotient:
\[
 (0,3,97,98),\ (0,5,77,105),\ (0,11,100,320),\
 (0,12,264,194),\ (0,14,290,62),\ (0,17,68,116).
\]
Indices are zero-based in the full old field basis, with the pure gauge slot \(0\) removed by selecting only transverse indices. The five-column design and target, using the integer \(J9\) numerator, are
\[
\left[\begin{array}{rrrrr|r}
 -6&-2&-2&0&0&18\\
 0&2&-2&0&2&9\\
 0&0&-2&1&4&3\\
 0&0&-2&0&-2&27\\
 0&2&0&0&1&0\\
 0&0&0&0&-2&0
\end{array}\right].
\]
The first five design rows have determinant \(72\); the augmented determinant is \(-864\). The shorter dual certificate takes rows 2, 4, 5 and 6 with weights \((2,-2,-2,3)\). It kills all five columns and evaluates to \(-36\) on the target. No common coefficients exist, even over the complex numbers. Overall scaling of the target or nonzero constant channel does not change this rejection. Repeating equivalent two-form carriers with the same separate canonical BF kinetics does not enlarge the linear span: each constant map is proportional to the same \(\Phi\), so the sum just replaces \(T\) by a weighted sum of maps in this five-dimensional space. Volume-dual Clifford or epsilon expressions do not add an independent column, by the character bound and independence above.

This rules out the specified two-form carrier as the sole degree-one Euler bridge, not mixed carriers or all origin-singular gauge sectors. It is distinct from the [larger universal carrier](physical-fk-gauged-bf-universal-euler-bridge-20261129.md), which does pass old OO but fails mixed and AA. No physical F/K or irreducibility claim changes.

[Exact checker](../scripts/fk/seal_component_bf_lambda2_low_jet.py) and [receipt](../results/component_euler_action_signature_20261129/bf-lambda2-low-jet-exact.json).
