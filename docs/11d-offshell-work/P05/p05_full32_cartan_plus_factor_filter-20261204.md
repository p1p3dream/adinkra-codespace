# A simple generic factor on the pinned plus trait, and a central filter

**Result.** A composition series over the actual pinned fraction field has exactly one graded presentation carrying the 256 ordinary null waves. Its generic field/gauge representation is simple over that field for the combined charges and connected little group. This is an existence result for a trait; it does not name the graded factor, claim absolute simplicity, or produce an eleven-momentum carrier. The saved plus lift also belongs to a smaller explicit central packet: at most **39 of 194** geometric twisted \(D_5\) isotypes, with no need to choose the geometric even/odd Fock label of the pinned sign. A single shifted quartic central element separates this packet from all excluded ambient labels.

## Exact filtration with actual gauge and equations

Let \(R=\mathbb Q[[\delta]]\), \(K=\operatorname{Frac}R\). Start with the pinned plus image from the [signed audit](p05_full32_cartan_pinned_theta_eigenlifts-20261204.md), inside the true gauge quotient; the incoming generic ideal gauge is the result of eliminating the actual relative gauge. Write \(U_{+,K}\) for this sign image. The equation map \(D_K:E_K\to S_K\) is an isomorphism onto the matched equation target. The sealed presentation has \(E_R,S_R\) free, \(D\) injective and \(\delta S_R\subset D(E_R)\).

Take a composition series \(0=V_0\subset\cdots\subset V_m=U_{+,K}\) in the category of the actual field representation of the 32 charges and the connected little group over \(K\). If a graded carrier is required, include grading in the definition of an invariant subspace and use a graded composition series. Existence uses finite dimension over \(K\), not diagonalization over an algebraic closure. Let
\[
 F_i=E_R\cap V_i,\qquad T_i=S_R\cap D_K(V_i).
\]
Each \(F_i,T_i\) is saturated in its ambient free lattice, as is each inclusion in its successor. The true quotient gauges are inherited by taking preimages in the field presentation; there is no additional gauge inferred from an eigenprojector. Since \(D_K\) is invertible,
\[
 D(F_i)=D(E_R)\cap T_i,\qquad
 \delta T_i\subset D(F_i).
\]
The first identity also gives injections of the successive equation cokernels into the larger ones. All these cokernels are killed by \(\delta\), so their injections remain injections after reduction. The snake lemma applied to the reduced source and target flags now gives
\[
 0\to\ker\bar D_{i-1}\to\ker\bar D_i
 \to\ker\bigl(\overline{D:F_i/F_{i-1}\to T_i/T_{i-1}}\bigr)\to0 .
\]
In detail, the next map would land in the cokernel of \(\bar D_{i-1}\), but its image is the kernel of the already injective cokernel comparison. Hence the wave filtration for the actual quotient is exact, not just an inequality for its ranks. Each matched map is generically invertible and has only units and simple positive orders.

Actual regular charges preserve the flags by intersection with their invariant generic subspaces and the actual entire lattices. The signed chain relation gives the same property on equations. A regular stabilizer or transition preserves a flag when its generic map is in the chosen connected stabilizer action or transports that flag. No arbitrary fraction-field group element is asserted to act regularly at null, and no invariance under disconnected transitions is inferred. All reduced field kernels inject in the null kernel of the full equation map. They are active-charge invariant, so each has dimension 0 or 256. The largest is 256 by the plus witness. Thus there is exactly one jump in a fixed composition series, and that graded factor has all 256 simple normal orders. Its generic module is simple in the chosen category by construction. Different composition series or choices inside repeating isotypes have not been shown to locate a canonical integral factor.

## Charge-commuting little-group action

For \(X\) in the generic little Lie algebra let \(J_X\) be its actual action and \(A_X\) its action on the charge labels with nondegenerate Clifford form \(g_Q\). If \(e_i,e^i\) are \(g_Q\)-dual, the canonical Clifford implementer is
\[
 L(X)=\tfrac14\sum_i Q(A_Xe_i)Q(e^i),\qquad
 [L(X),Q(v)]=Q(A_Xv).
\]
The implementers are a Lie action of the infinitesimal spin lift. Therefore \(M(X)=J_X-L(X)\) is a commuting little Lie action on the multiplicity of the full left Clifford simple. Both terms preserve true incoming generic gauge and the plus contraction-kernel image. Consequently central operators in \(M\) are defined on the **actual** generic quotient, without asking a coefficient projector to preserve gauge. The calculation can use the split Morita representation over \(K\): both active and radical blocks of \(g_Q\) are hyperbolic, including the latter with its common nonzero factor \(\delta\). One may also extend the constants to compute geometric characters, but not to define the composition series above.

Under the transverse \(\operatorname{Spin}(9)\) the lift is a scalar **after removing the active left spin action**, not a scalar for \(M\) alone. To keep that property, take the coefficient-only section used to construct \(h\) to be \(\operatorname{Spin}(9)\)-equivariant. This is possible over \(R\): decompose the finite constant coefficient representations into compact isotypes and split the surjections on their free multiplicity modules. Equivalently take the invariant part of a section using reductivity in characteristic zero. This does not mix theta degrees or affect the integral eigenlift. The normalized right volume commutes with the compact action and the active left charges, so the plus lift has the same scalar-multiplicity property. On the generic line the full left spin action restricts to the sum of its active and radical implementers. Thus the active-Morita scalar lift is in the \(\operatorname{Spin}(9)\) invariants of \(S_{\rm rad}^L\otimes M_+\). The radical left Clifford spin module there is \(44\oplus84\oplus128\). A geometric \(D_5\) summand of \(M_+\) which contains none of these types under restriction cannot occur in this lift.

## Exact character and central certificate

Before gauge, the geometric multiplicity character is the transverse gamma-traceless two-form spinor tensored with one right-volume half. The coefficient character is
\[
 (\Lambda^2 V_{10}-V_{10})\,(16_++16_-).
\]
For the right spin factor, choose one of the two isotropic half-spinors of weights \(\frac12(\pm1,\ldots,\pm1)\) with fixed sign product, and take its even or odd exterior algebra. Its total torus weight is zero, so there is no Fock determinant twist in the Lie character. The actual gauge quotient can only remove copies from these ambient characters. The checker performs the Weyl-alternant multiplicity extraction and uses the orthogonal interlacing rule for \(D_5\downarrow B_4\); see [Molev's branching formula](https://arxiv.org/abs/math/9902060). It also checks restriction dimensions for every ambient \(D_5\) label and checks the radical \(44,84,128\) character independently.

| Auxiliary right Fock parity | Ambient geometric labels | Eligible for the lift |
|---|---:|---:|
| Even | 92 | 18, all through the \(128\) |
| Odd | 102 | 21, through the \(44\) or \(84\) |
| Union without a sign-to-parity identification | 194 | 39 |

All ambient multiplicities and the eligible weights are listed in the receipt. These are upper bounds from a representation that surjects onto the actual multiplicity quotient, not assertions that all survive gauge. The selected set is invariant under the \(D_5\) diagram involution, which changes the last highest-weight coordinate's sign.

The quadratic Casimir alone has fourteen eligible/excluded collisions. Use the Harish-Chandra central element with eigenvalue
\[
 z_4(w)=\sum_{i=1}^5(w_i+2\rho_i)^4,\qquad 2\rho=(8,6,4,2,0)
\]
for the doubled highest weight \(w\). This shifted character prescription specifies the degree-four element, including its lower-degree normalization. It is fixed by the diagram involution, so central descent holds for the actual \(K\)-form of the little algebra. The computed eigenvalue sets consist of **30 eligible and 94 excluded, disjoint even when both Fock parities are retained**. Interpolating \(1\) and \(0\) on these sets gives a polynomial filter of degree at most 123 over characteristic zero in the charge-commuting central operator. All divides are by distinct constant eigenvalue differences. Because the saved plus lift is fixed by this packet projector over \(K\), it lies in the saturation of the filtered generic image with the same integral representative. One can refine the composition series through this wave-preserving packet.

No quartic operator was applied to the saved cochain. To identify the single surviving factor within the packet, the next missing literal map is the shifted quartic operator of \(M(X)\) on the **actual plus ideal/gauge quotient**, restricted to the eligible central blocks. Resolve its block images with the genuine gauge and their \(E_R,S_R\) saturations; a nonzero generic projection alone is not a null-wave membership test. Repeated copies within a central block require a further choice or filter. No additional momentum chart, gauge solve, or metric contraction was used.

[Exact character and filter receipt](p05_full32_cartan_plus_factor_filter-20261204.json) · [Checker](../../../scripts/offshell11/p05_full32_cartan_plus_factor_filter.py).
