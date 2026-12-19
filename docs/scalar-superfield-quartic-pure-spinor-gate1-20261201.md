# Gate 1: the level-16 scalar assignment has zero null pure-spinor image

1 December 2026. Scope: polynomial ambient flat-superspace \(D,p\) operators restricted to the actual quartic source, with the ordinary undressed three-form assigned to level 16. This excludes this map class at the assigned weight. It does not exclude maps intrinsic to a changed presentation or establish an equation or action.

## Types, engineering weight, and prior coverage

Let \(P=\operatorname{Sym}(\Sigma_D^\vee)/(\lambda\Gamma^a\lambda)\) be the minimal pure-spinor ring, where \(\Sigma_D\) denotes the covariant derivative-label spinor with the archived charge variance. Let \(B^g=P_g\otimes U\), with universal coefficients over \(\mathbb C[p]\), and \(d=\lambda^\alpha D_\alpha:B^g\to B^{g+1}\). The vector quadrics give \(d^2=0\). Use the actual ordinary source and gauge
\[
 C'=C_\sigma\cap\ker(B^2-36s),\qquad G'=\ker(F_{\rm sel}|_{C'}),\qquad s=p^2.
\]
The notation \(B\) without a superscript is the archived quadratic scalar derivative operator. The maps sought are \(j:C'\to B^3\) and \(h:G'\to B^2\), where \(j|_{G'}=dh\) is a polynomial identity, and \(j\) is considered modulo \(j\mapsto j+db\) for \(b:C'\to B^2\). No equation \(dj=0\) is imposed on every source field.

In [the reference normalization](https://arxiv.org/pdf/1001.0112), the fermionic pure-spinor superfield has dimension \(-3\), \(d\) has dimension zero, and its physical term is \(\lambda^3 C_{\alpha\beta\gamma}\). Thus \([D]=1/2,\ [p]=1,\ [\theta]=[\lambda]=-1/2\), and \([C_{\alpha\beta\gamma}]=-3/2\). For the undressed geometric three-form \(C_{abc}\), three vector indices instead of spinor indices raise the dimension by \(3/2\), so \([C_{abc}]=0\). Identifying this field with a level-16 coefficient of the ordinary even scalar sets \([U]=-8\). This is a declared assignment, suggested by the [level-16 inventory](adynkra-11d-scalar-quartic-inventory-preflight-20260913.md); it is not a theorem that the quartic polynomial source contains an independent undressed three-form through the origin. In this assignment the derivative weight in units \([D]=1\) is \(w=13\) for \(j\) and \(w=12\) for \(b,h\), with the constrained parameter \(G'\) using the same weight as the source through its inclusion.

Allowed operators on this gate are finite sums of constant Lorentz tensors applied to homogeneous momentum and Weyl-ordered \(D\) symbols, with minimal polynomial \(\lambda\) coefficients. In particular the entire **ambient** space for \(j\) is
\[
 \bigoplus_{(r,m)=(13,0),(11,1),(9,2),(7,3),(5,4),(3,5),(1,6)}
 \operatorname{Hom}_{\operatorname{Spin}(11)}
 \bigl(\operatorname{Sym}^mV,\ P_3\otimes\Lambda^r\Sigma_D\bigr).
\]
The analogous list for \(b,h\) uses \(P_2\) and \((r,m)=(12,0),(10,1),\ldots,(0,6)\). The odd then even derivative parities agree with the source-to-fermionic-field and its gauge lift. Normal ordering converts the symmetric \(DD\) parts into \(p\), so these are all bidegrees of the declared ansatz. \(P_g\) already quotients out quadric multiples. Further redundancies are operators vanishing on the actual indicated source or gauge and the exact shifts \(db\). An explicit basis and multiplicities of the global quotient Hom spaces are not needed for the vanishing below: it holds for every slot before those additional quotients. This does not solve the global gauge-identity system for symbols with zero null image.

The [earlier pure-spinor source comparison](adynkra-11d-pure-spinor-source-comparison-20260912.md) compared component gauge and equation arrows to a free resolution. The [first-momentum comparisons](adynkra-11d-first-momentum-metric-global-comparison-proof-20260913.md) start from already typed component fields. They do not give a map on \(C'\) or a lift on \(G'\). The [quartic through-origin obstruction](adynkra-11d-scalar-quartic-graviton-lift-obstruction-20260913.md) concerns an independent undressed graviton, not the null three-form comparison. The [whole-fibre head obstruction](scalar-superfield-quartic-source-null-readout-20261201.md) also does not by itself exclude the closed part of an off-shell cochain map. The calculation below gives a separate obstruction without assuming closure on the full input.

## Actual quartic null representatives have at least thirteen radical factors

Use the split normal frame \(p(s)=k+(s/2)n\), with the actual polynomial kernel taken before specialization. In the left-Clifford PBW presentation the [archived full operator identities](constrained-construction-scalar14-sl2-compression-audit-20260913.md) give an auxiliary \(\mathfrak{sl}_2\): its Cartan is \(N-8\) for radical PBW degree \(N\), and \(B(1)\) is the conjugate axis \((E+L)/2\). They hold before restriction to the invariant scalar slice. The [controlled scaling](constrained-construction-scalar14-operator-coordinate-contract-20260913.md) is \(B(s)=t\,t^{-N}B(1)t^N,\ t^2=s\). The full spectrum of \(N\) is \(0,\ldots,16\), so only integer spins \(j\le8\) occur, and only \(j=6,7,8\) can contribute to the \(\lvert B(1)\rvert=6\) sector.

On a spin-\(j\) string, a \(+6\) axis vector is proportional to \((x+y)^{j+6}(x-y)^{j-6}\) in the monomial convention where \(x^{2j}\) has \(N=8+j\). Its two highest coefficients, at \(N=8+j,7+j\), are \(1,12\), both nonzero. The degree parity involution \((-1)^N\) exchanges the \(+6,-6\) lines, so the two one-dimensional parity parts of their sum have leading degrees \(8+j\) and \(7+j\). This uses both charge signs; the two leading components are independent in their respective degree/parity spaces. Direct sums of the strings can be split over the constant field, with the decomposition preserving \(N\).

For a parity line with top degree \(d_*\), its saturated \(O\)-kernel generator is \(t^{d_*}t^{-N}u\), with \(u\) its constant parity vector. All powers are integral powers of \(s\), and the coordinate at \(N=d_*\) is a unit, so this is the full \(O\)-lattice on that line. Across all strings, the regular null specialization of \(\ker(B^2-36s)\) therefore lies in \(N\ge13\). The old source constraints can only shrink this image. In the full ambient PBW module, this means
\[
 \operatorname{image}(C'_O/sC'_O\to U_O/sU_O)\subset J_{\mathrm{rad}}^{13}(U_O/sU_O),
\]
where \(J_{\mathrm{rad}}\) is the ideal generated by the sixteen radical derivatives. It satisfies \(J_{\mathrm{rad}}^{17}=0\) at null momentum: all sixteen radical generators anticommute with zero contraction, including against the active generators. The fixed active Clifford factor does not affect the filtration. This calculation would not apply to the larger kernel of \(B(0)^2\) recomputed on the null fibre.

## The nonzero-null 84 test vanishes before taking cohomology

In the archived boost normalization \(k\) has weight \(+2\); the radical derivative labels have weight \(+1\) and active labels have \(-1\). This is the same convention used in [the null specialization of the \(p^4 D^8\) channel](scalar-superfield-constrained-null-base-change-20261201.md). The \(\lambda\) factor paired with a radical \(D\) has weight \(-1\), and the one paired with an active \(D\) has weight \(+1\), so \(d\) is invariant as a tensor. Write \(l\) for the number of radical \(D\)'s in a Weyl coefficient of degree \(r\), and \(b\) for the number of radical-dual \(\lambda\)'s in degree \(g\). At \(p=k\), an equivariant map on \(k^{\odot m}\) must produce boost weight \(2m\); hence
\[
 2l-r+g-2b=2m,\qquad 2(l-b)=(r+2m)-g.
\]
The pure-spinor ideal is boost-stable, so this count can be performed on an equivariant representative before passing to \(P_g\). For \(j\), \(r+2m=13,\ g=3\); for the ambient \(b,h\) lifts the values are \(12,2\). Each case gives \(l=b+5\ge5\). Terms with fewer than five \(D\)'s have no such null coefficient at all. The others are all in \(J_{\mathrm{rad}}^5\) on the null fibre.

Thus every \(j\) in the declared class kills every actual specialized quartic source representative:
\[
 j(k)(\bar C')\ \subset\ P_3\otimes J_{\mathrm{rad}}^{18}\bar U=0 .
\]
By Lorentz covariance this applies at every nonzero complex null momentum. The \(84\) part of \((\operatorname{im}j\cap\ker d)/(\operatorname{im}j\cap\operatorname{im}d)\) is zero without an exactness computation; no nonzero representative or dual witness is called for. The result holds before testing \(jG'=dh\), so gauge descent cannot rescue the assigned ambient bridge.

The weight bound more generally kills odd weights \(w>9\) for a degree-three ambient operator on this source. It does not cover a different engineering assignment, or an intrinsic regular polynomial map on \(C'\) supplied by a resolution and not representable by an ambient \(D,p\) polynomial of the declared weight. Claiming such a map requires its actual typed presentation, normalization, and gauge lift; replacing it by a pointwise map or dividing a raw image by \(s\) is not a representative. No large solve, further branch, or GPU job was launched.
