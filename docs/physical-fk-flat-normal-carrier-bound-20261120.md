# A size and splitting obstruction for flat physical carriers

20 November 2026. The frozen F/K comparison identifies a 256-dimensional physical simple module on a smooth null fibre. In the category below, a finite flat carrier for all 32 superderivatives with that physical simple as a null subquotient has generic rank at least **2,883,584** with transverse Spin(9) covariance, or **3,538,944** with the full generic Spin(10) stabilizer. These are vector-space ranks of the full derivative carrier, not counts of independent auxiliary fields. No construction attaining either bound is claimed.

## Carrier category

Extend scalars to an algebraically closed characteristic-zero field \(k\); this does not change rank. Work over \(O=k[[t]]\) on the pinned normal line \(p(t)=(1+t,1-t,0,\ldots,0)\), with \(q=p^2=-4t\). Let \(M\) be finite free over \(O\), with the actual right charge algebra and an algebraic action of the common transverse Spin(9) compatible with conjugation on the charges. A finite flat module over \(O\) is free. In the generic Spin(10) case require a compatible action of the full nonnull stabilizer, restricting to the same transverse action.

The reduced carrier \(M_0\) must have the normalized physical simple \(H_{\mathrm a}\) as a subquotient for the active algebra and Spin(9). The separate splitting assertion below requires a full-charge quotient \(M_0\to H_{\mathrm a}\), with the null radical acting by zero on the quotient. The subquotient hypothesis alone allows physical equations to be taken only after restriction to the shell.

## Exact generic rank constraints

The pinned bracket gives sixteen active charge squares \(1\) and sixteen normal charge squares \(t\), after removing a common phase. The active algebra is \(\operatorname{End}(H_{\mathrm a})\) over \(O\). Both charge blocks transform as the transverse 16-dimensional spinor. In the generic field the full Clifford algebra has simple dimension \(2^{16}=65,536\). Relative to the active matrix algebra a generic simple is \(H_{\mathrm a}\otimes H_{\mathrm r}\), where \(H_{\mathrm r}\) is the 256-dimensional Clifford simple of the sixteen normal charges. Multiplying the normal charges by the active volume element makes them commute with the active algebra and preserves transverse equivariance.

Set \(V=\operatorname{Hom}_{\mathrm{active}}(H_{\mathrm a},M)\). The active matrix algebra gives \(M=H_{\mathrm a}\otimes V\) over \(O\), and passage to \(V\) is exact and commutes with reduction. The physical subquotient supplies a trivial Spin(9) subquotient of \(V_0\). Semisimplicity makes this a trivial character summand. The algebraic transverse action has constant torus character: every weight space over \(O\) is a direct summand of a finite free module and has the same rank in both fibres. Thus the generic multiplicity space \(V_{\rm gen}\) also has a Spin(9) invariant.

Over the split generic field, \(V_{\rm gen}=H_{\mathrm r}\otimes W\), where \(W\) is the multiplicity of the full Clifford simple. The stabilizer acts on the simple by implementing its rotation of the charge space through the Clifford spin action. The simply connected stabilizer lifts to the spin group of that space, and any two compatible actions on a simple differ by a one-dimensional character, trivial for these connected semisimple groups. Thus the generic Spin(10) action, when present, makes \(W\) a Spin(10) representation restricting to the same transverse multiplicity action. The exact signed Fock weight replay gives
\[
H_{\mathrm r}\big|_{\mathrm{Spin}(9)}
  =\operatorname{Sym}^2_0(9)\oplus\Lambda^3(9)
    \oplus(9\otimes16)_{\gamma\text{-traceless}}
  =44\oplus84\oplus128.
\]
In particular \(H_{\mathrm r}\) itself contains no singlet. For \(H_{\mathrm r}\otimes W\) to contain one, \(W\) must contain the dual of one of these irreducibles. Hence \(\dim W\ge44\). A one-copy massive Clifford continuation is excluded in this category, irrespective of the descendant.

If \(W\) is a Spin(10) representation, its restriction must contain one of the same three transverse types. The only irreducibles of dimension below 54 are \(1,10,16^+,16^-,45\). Their restrictions are \(1,\ 9+1,\ 16,\ 16,\ 36+9\), none of which qualifies. The 54-dimensional traceless symmetric tensor restricts to \(44+9+1\). It provides the first possible representation capacity, not a flat realization with physical gauge maps. The bounds are \(44\cdot65,536\) and \(54\cdot65,536\), respectively.

## A physical quotient cannot split off the full reduced carrier

Fix a normal charge \(r\) with square \(t u\), \(u\) a unit. On \(M_0\) its reduction \(d\) obeys \(d^2=0\) and is exact: if \(d(\bar m)=0\), choose a lift \(m\) and write \(mr=tn\). Then \(t u m=m r^2=t(nr)\), and flatness gives \(\bar m=\bar u^{-1}d(\bar n)\). Thus \(\ker d=\operatorname{im}d\).

For a full-charge quotient \(\pi:M_0\to H_{\mathrm a}\), the map \(\pi\) kills \(\operatorname{im}d\). Every right-charge section would land in \(\ker d\), so no section exists. Even for an arbitrary linear section \(s\), \(ds\) is injective and lands in \(\ker\pi\). This does not exclude a splitting after restricting to a separate equation kernel or taking a nonflat quotient.

For a section respecting the active matrix algebra and the common Spin(9), the combined normal-charge response has **4,096 independent image directions**. Such a section exists by transverse semisimplicity in the active multiplicity space. After the volume twist, the combined response \(R_{16}\otimes H_{\mathrm a}\to\ker\pi\) is a map out of the irreducible 16-dimensional transverse spinor in that multiplicity space. Single-charge injectivity makes the map nonzero; irreducibility makes it injective. This result concerns the whole reduced carrier, not the [more specific nonsplitting in the selected frozen equation kernel](physical-fk-frozen-null-radical-extension-20261119.md).

## Verification

The [integer replay](../scripts/fk/verify_physical_flat_normal_carrier_bound.py) recomputes the constant and normal charge brackets, checks the 36 transverse rotations on the two charge blocks, and traces their simultaneous Cartan projectors. It checks the signed Fock weights and the exact Weyl dimensions of the five fundamental and all fifteen two-fundamental weights. The Weyl dimension product is monotone in each nonnegative Dynkin label, so those pairs bound every label of total weight at least two. The inputs bind the [selected physical chart](physical-fk-frozen-physical-normal-equation-kernel-20261119.md). [Replay receipt](../results/fk_eq40_20261031/physical-fk-flat-normal-carrier-bound-20261120/sealed.json).

This is a necessary condition on a proposed flat covariant parent before equations of motion. It does not identify the 77-column diagnostic with the full physical curvature or supply the frozen matter gauge arrow \(K\).
