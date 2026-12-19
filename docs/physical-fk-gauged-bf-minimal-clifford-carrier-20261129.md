# The 66-dimensional Clifford carrier is enough for the old Euler bridge

29 November 2026. This refines the [1024-dimensional universal carrier](physical-fk-gauged-bf-universal-euler-bridge-20261129.md). The result is exact old-fermion OO cancellation, not a full off-shell multiplet.

## Scope and the shared returns

Use the polynomial \(1/9\)-form BF module with separate kinetic terms, independent actual wedge gauges, and fixed actual old fields, action and supersymmetry blocks. The allowed canonical carriers are direct sums of the six spinor-endomorphism summands \(W_k=\Lambda^k V\), \(k=0,\ldots,5\), using the canonical pairing with their duals. This is a specified class, not an enumeration of all possible gauge modules. The original scalar and two-form carrier failures need not persist under a direct sum of different carrier grades.

For \(W_k\), gauge and Lorentz covariance force the constant one-form return to be a scalar multiple of \(P_x(v^*\otimes w)=v^*\otimes c(w)x\), with the primal charge coordinate \(x\) bound to the actual FB coefficient chart. The nine-form return has no constant term. The [two-step Koszul argument](physical-fk-gauged-bf-lambda2-low-jet-20261129.md) applies to every carrier: the only relevant linear nine-form return modulo the actual old gauge is \(T_xD(p)\), where \(D(p):A_9\to A_1^\vee\) is contraction in volume-dual coordinates. Both relevant jets are represented by \(L_x=(P_x,T_xD)\), \(M_x=(-T_x^{\mathsf T}E,Z_x)\) and \(D Z_x=-P_x^{\mathsf T}E\). The construction of \(Z_x\), the polynomial action and gauge identities, and the absence of added local modes including at nonzero null momentum are as for the universal witness. The first-order one-form return does not enter the \(L_0M_1+L_1M_0\) coefficient.

For \(T_x\), write \(u,v\) for the output test vector and input vector and transport the dual carrier to \(w\) using the Lorentz metric. In order, the structures are
\[
 \langle u,v\rangle c(w),\quad
 c(u\wedge\iota_v w),\quad
 c(v\wedge\iota_u w),\quad
 c(\iota_v\iota_u w),\quad
 c(u\wedge v\wedge w).
\]
Omit nonexistent contractions at degrees zero and one. Clifford grades above five in the final wedge are evaluated as full products, or equivalently by volume duality. The dimensions of the complete spaces for carrier grades \(0,\ldots,5\) are \(2,4,5,5,5,5\). These are checked by independent type-\(B_5\) character counts and 26 exact independence controls, one isolating each displayed structure. Independence follows by choosing \(u=v\) outside \(w\), exactly one vector in \(w\), both distinct vectors in \(w\), or both distinct vectors outside \(w\) as appropriate. Each isolated Clifford product is nonzero.

## A literal full replay with grades one and two

For \(W=V\oplus\Lambda^2 V\), dimension **66**, the coefficients of \(T\) in the stated basis are these integer numerators over 108:
\[
\begin{array}{c|rrrrr}
k&1&2&3&4&5\\ \hline
1&-18&-3&-9&\text{absent}&9\\
2&-9&9&-18&-9&-9
\end{array}
\]
Here column numbers refer to structure positions, not Clifford grade. The replay checks
\[
 P_a T_b^{\mathsf T}+T_a P_b^{\mathsf T}
 +P_b T_a^{\mathsf T}+T_b P_a^{\mathsf T}=J9_{ab}/54
\]
on **all 65,421,312 entries** of the 528 full \(352\times352\) tensors, not just timelike transverse indices. This uses signed integer scatter, not dense auxiliary matrices. Multiplication by \(E(p)\) and the authenticated old homotopy implement the complete all-momentum old-fermion cancellation modulo the actual old gauge; no old equation of motion is imposed on the field quotient.

The compressed carrier has 726 one-form and 3,630 nine-form raw components. Its generic new quotient adds 1,320 even directions and no odd ones, versus 20,480 even directions in the universal witness. The same shared returns still fail mixed closure. At \(p=0\), charges \((0,16)\) give an even-auxiliary-to-old-boson coefficient \(-2\) from the one-form with vector slot 0 and vector-carrier axis 2 into old boson coordinate 3. All polynomial gauges vanish at that momentum. The total nonzero-momentum parity dimensions are \(1{,}495\mid320\), so a full simultaneous realization still needs a different graded module and more coupled equations, not padding or another isolated OO test.

## Complete finite support classification within the declared class

The target consists of equivariant symmetric coefficients in \(\operatorname{Sym}^2(C^\vee)\otimes\operatorname{Sym}^2F\), where \(C\) is the charge spinor and \(F=V^*\otimes S\) is the old gravitino. The charge grades \(1,2,5\) contribute invariant dimensions \(3,4,4\) respectively. The count uses
\[
 \operatorname{Sym}^2(V\otimes S)=
 (\operatorname{Sym}^2 V\otimes\operatorname{Sym}^2 S)
 \oplus(\Lambda^2 V\otimes\Lambda^2 S)
\]
and the signed Clifford symmetry at every \(k=0,\ldots,5\), verified in the actual real chart. The complete 26-column design on 11 literal semantic cells has exact rank 11. The upper bound and this rank prove that evaluation on the 11 cells is injective on the **whole invariant target space**. The literal 66-carrier replay above proves that the actual \(J9\) belongs to that space. Consequently solving on those cells classifies all supports exactly for the full tensor. This is a dimension-and-injectivity argument, not an inference from a spot-check fit. The alternative supports below were classified by this argument; only the 66-carrier witness was also directly streamed over all tensor entries.

| Inclusion-minimal support in grades | Carrier dimension |
|---|---:|
| \(1,2\) | 66 |
| \(1,3,4\) | 506 |
| \(2,3,4\) | 550 |
| \(1,3,5\) | 638 |
| \(2,3,5\) | 682 |
| \(1,4,5\) | 803 |
| \(2,4,5\) | 847 |
| \(3,4,5\) | 957 |

Grade zero never occurs in an inclusion-minimal support. Repetitions of equivalent canonical copies do not create new coefficient directions because each grade has a one-dimensional constant \(P\) channel; repeating it only changes the combined coefficients in \(T\). For an independent elementary check on minimal dimension, the two maximal supports of size less than 66 are \(\{0,1\}\) and \(\{0,2\}\); both have explicit left-annihilator vectors in the receipt, with target pairings \(-9\) and \(12\). Every smaller support is contained in one of them. Thus **66 is the minimum carrier dimension for this canonical \(1/9\) BF Euler bridge**, not a minimum for a complete supersymmetric module or for another auxiliary architecture.

[Exact checker](../scripts/fk/seal_component_bf_grade12_compression.py) and [receipt](../results/component_euler_action_signature_20261129/bf-grade12-compressed-oo-exact.json). The receipt records all semantic rows, design matrices, basis counts, rational supported combinations and the remaining literal mixed residual. The field \(\texttt{one\_pre\_Euler\_solution\_for\_J9}\) is normalized to \(J9\), not \(J9/54\); divide those entries by 54 to use them as coefficients of the physical \(T\). Independent frozen F/K and irreducibility are unchanged.

## Transport of the original universal return

The original matrix-unit construction itself lies in this canonical all-grade space. Let \(\mathsf A\) send the 1,024 ordered Clifford words \(c(e_I)\), \(0\leq |I|\leq5\), to their coefficients in the real matrix-unit basis of \(\operatorname{Hom}(C,S)\). In the authenticated primal chart, \(\mathsf A^\mathsf T\mathsf A=32I\), so the dual change is \(\mathsf A^{-\mathsf T}=\mathsf A/32\), not \(\mathsf A\). This matrix statement is a coordinate identity, not an assumption of a positive Lorentz-invariant form. The Lorentz metric takes the exterior basis dual back to the exterior basis with a minus sign for words containing the timelike axis.

The vector and spinor return \(P_a\) is ordinary evaluation \(P_a(X)=Xa\). The original \(T_b\) is the canonical currying of \(J9_{ab}/216\); in matrix-unit coordinates its transpose at charge slot \(a\) is \(J9_{ab}/216\). Evaluation and currying are equivariant. The earlier all-cell match by the covariant 66-carrier solution establishes covariance of the literal \(J9\), so it also establishes covariance of this transported universal return. The finite inventory above then makes the 26 isolating cells sufficient to recover its coefficients globally.

In the same structure order as before, the physical coefficients of this original universal \(T\) are the following integers divided by \(32\cdot216\):
\[
\begin{array}{c|rrrrr}
k&1&2&3&4&5\\ \hline
0&375&-&-&-&-93\\
1&-15&63&-633&-&-51\\
2&-375&87&-273&93&-15\\
3&-201&21&93&51&87\\
4&-57&21&-51&15&-21\\
5&-15&-57&15&-87&21
\end{array}
\]
Exact cross-checks compare 134,528 additional transported cells directly with the archive. Flipping the timelike exterior dual sign fails 1,644 cells. The joint design has rank 11 and affine solution dimension 15 with unit canonical \(P\) in each grade. This dimension refers to the BF return coefficients only, not the earlier parent-search candidate space.

None of this coefficient freedom repairs even mixed closure in the ungraded BF architecture. At \(p=0\) the old and BF gauge maps vanish, the nine-form return vanishes, and the diagonal auxiliary-one-form-to-old-boson residual is \(2B_a P_a\). The checker exhibits a literal nonzero cell at \(a=0\) in each of the six canonical grades with a unit-normalized \(P\). Because each input carrier is separately testable, any nonzero constant return leaves a residual when there is no odd auxiliary path. Repeated copies of a grade cannot cancel a residual on independent raw input fields. Nonzero \(P\) is necessary for the old Euler correction, so the entire canonical OO family fails this mixed gate unless the graded architecture changes.

[Transport checker](../scripts/fk/seal_component_bf_universal_clifford_transport.py) and [exact transport receipt](../results/component_euler_action_signature_20261129/bf-universal-clifford-transport-exact.json).
