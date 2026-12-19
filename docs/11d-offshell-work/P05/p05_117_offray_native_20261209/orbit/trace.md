# Partial active trace and exact sphere Reynolds

**Yes for the normalized full left trace, given a genuine compact-scalar multiplicity input and the canonical tensor action.** Use a common compact-equivariant Morita frame F=S⊗V, with S the left 256-state active simple and V the multiplicity space. Choose the active matrix units E_bc in this frame, with ordinary partial trace (not supertrace). In a raw implementation, E_b0 raises the fixed left vacuum to slot b and E_0b lowers its output to the same vacuum. If w belongs to V^K, define
$$
 f(v)=\frac{1}{256}\sum_b E_{0b}T(v)E_{b0}w\in V .
$$
Here the vacuum copy on the RHS means the canonical V identification, and T(v) denotes the raw transition with direction v (not a single compressed angular sample). Require actual compact covariance
$$
 T(kv)=(U(k)\otimes R(k))\,T(v)\,(U(k)^{-1}\otimes R(k)^{-1})
$$
or its two-space version with the same active implementation on each side and separately equivariant multiplicity coordinates. Ordinary partial trace cancels the entire left conjugation, yielding f(kv)=R(k)f(v) because w is invariant. Thus the averaged full trace is simply the direction average of f(v); no rotating left basis or separate Clebsch insertions are necessary. The same holds componentwise against a fixed detector on V: after averaging only its invariant part survives. The normalized trace of the identity is one; replacing it by supertrace would annihilate the identity of the balanced physical supermodule.

This does not prove that a particular raw lift of w is invariant, that the archived E_bc implement the active units on both endpoint frames, or that I and P used in a literal overlap coincide with these fixed Morita identifications. If w is not invariant, the extra orbit variable is R_in(k)^−1 w, and the vector stabilizer need not fix it. One must then insert the relevant multiplicity Clebsch maps or perform a compact projection on the joint tensor of the axis factors and that mark. Likewise noncompatible left endpoint conjugations leave the intertwiner between their active frames inside the trace, and an angularly varying P or I not absorbed in the same compact action contributes its own tensor factors. These are coefficient-level prerequisites, not issues that a numerical spherical quadrature would correct.

## Bounded tensor moments

In the affine slash transition the inverse coordinate substitution on each raw spinor letter is affine in v divided by s. Here s²=1−2δ, and v ranges on the orbit of the transverse vector of fixed nonzero squared radius R², in the compact vector metric. Provided the embedding, matrix units and detector in the common cochain frame are fixed, a quartic lambda term with theta degree n has direction degree at most 4+n≤36. Its first δ coefficient still has this bound: the normal derivatives of s and of the slash coefficients do not add a v factor beyond those already present. This also applies to finite sums of such terms and to a fixed differential or projection independent of the orbit direction. A separate direction-dependent mark would invalidate that degree count unless its degree is added and its transformation established.

For dimension d=9 and the compact metric tensor g, odd moments are zero. The exact even moments through degree 36 are
$$
 \langle v^{i_1}\cdots v^{i_{2m}}\rangle
 =\frac{(R^2)^m}{9\cdot11\cdots(9+2m-2)}
   \sum_{\text{pair partitions }P}
       \prod_{(a,b)\in P} g^{i_a i_b},\qquad 0\le m\le18 .
$$
For m=0 the empty products are one. To see this, the invariant symmetric tensor is a scalar multiple of the metric symmetrization: the invariant homogeneous polynomial on one dual vector is a power of its squared length, since the compact group is transitive on each nonzero real sphere. Tracing one pair gives the factor d+2m−2, and the left side traces to R² times the previous moment. This proves the denominator and extends over the split coefficient field. Use the actual metric and actual radius in archived coordinates, not a positive-definite unit-coordinate convention copied onto null labels. As a computational route, transpose the moment contractions onto a compact sparse detector before querying any seed coefficients; the formula is a finite bound, not a claim that dense degree-36 enumeration is cheap.

## Necessary trace test for reciprocity

Let the actual compact-averaged overlaps have common pairing coordinates and (M_\pm=M_{\pm,0}+\delta M_{\pm,1}+\cdots). First verify (M_{+,0}^\dagger M_{-,0}=I). If fixed even coordinate changes normalize both null blocks to I, the necessary first-jet test is
$$
 \operatorname{tr}(M_{-,1})+\operatorname{tr}(M_{+,1}^\dagger)=0.
$$
Without normalization use
$$
 \operatorname{tr}(M_{-,0}^{-1}M_{-,1})+
 \operatorname{tr}((M_{+,0}^\dagger)^{-1}M_{+,1}^\dagger)=0.
$$
This is the logarithmic first derivative of the determinant reciprocity condition. Pairing matrices moving with δ require their logarithmic first derivatives too, or an exact reciprocal common-frame trivialization first. In the fixed frame, the normalized Morita partial trace feeds this test by applying the correct multiplicity readout; it cannot substitute for the opposite product if that readout does not describe the actual overlap. A nonzero sum falsifies strict reciprocity; zero is necessary only and does not see trace-free defects. On the purely scalar subspace it tests that order, not every higher order or the higher cyclic structures.

No physical or old rank read. This supplies the bounded downstream trace target and its actual frame gates, not a computed trace.
