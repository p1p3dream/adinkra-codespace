# Sol hand receipts, boundary tests and orientation

For STRICT-DECISION.md, outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

These are hand responses to specific arguments, not reviews of every
file or executions of the readers. L34 uses the actual axial weights
of M5-TOR-BORDER, not the conditional example in the third response.
PAIR-TRAIT D and PAIR-ORIENTATION D are later extensions. No charged
tower existence decision follows. The packet below binds the writeup.

    b0d45c6fb6536ec796e9cad3e98fc4539f374edc22f24776cfc00fb2fa9a5ca0  m5-border.sha256

    748261659166a18c9eacd0d0be2ce1361f010ecb02df8b7b1a68e26196ff7374  orientation117.sha256

## 01a27604-8726-7e51-8725-e990cd85d28f at 2026-12-14T19:27:42.128482+00:00

Original text SHA256: bd140002acd5ae3d91777fcec0f1c4858271c679516116e27df6b0b3f2c3d97e

**A. A regular row rules out an entirely uncharged null fibre for the fixed \(Z=r\Omega_B\) pair.** Localize the field lattice at the generic null prime \((r)\). If every \(Z_{ij}\) vanishes on its reduction, then \(B=Z/r\) preserves that localized lattice. So does the polynomial zero-eigenline projector \(P(B)\). But generically \(rP=p\otimes p^\flat\). Choose a diagonal entry with \(p_i\) a unit at \((r)\). Iterating the identity and applying any regular scalar row makes its value on every section divisible by \(r^n\) for all \(n\), hence zero. This strengthens the normalized-projector obstruction: stability under \(B\) need only hold at the generic null trait. A visible candidate must turn off \(Z\) on the ordinary 256, **not** on the whole null field fibre.

**B. The scaled spectrum does reach the uncharged punctured null locus.** Choose null \(e,f\) with \(e\cdot f=1\), and set \(p(u)=e+\tfrac12u^2f\), so \(r=u^2\). This is \(u\) times the boost of \(e+\tfrac12 f\) with \(e\mapsto u^{-1}e,\ f\mapsto uf\). Transport any admissible normalized \(B\) from that non-null reference point. A two-form has boost weights only \(-1,0,1\), so \(r\Omega_B\to0\). Thus \((e,0)\) belongs to the **scaled** central closure even though the published unscaled incidence lattice has empty punctured null fibre. A faithful finite core over the scaled central ring has a nonzero joint quotient there by Nakayama. That gives an active Clifford module, but not necessarily the ordinary wave: after killing the radical and taking null-translation coinvariants it can still be \(F_{256}\otimes M\) with no trivial, correctly graded \(\mathrm{Spin}(9)\) multiplicity.

**C. The remaining construction gate is precise.** Find an equivariant quotient of the null field reduction onto the ordinary \(44+84\mid128\), with zero central charges and trivial null rotations. If \(P\subset L\) is its preimage, then \(rL/rP\subset P/rP\) turns that quotient into an actual wave submodule. A locally split version would feed the existing equation and first-normal construction. It would still need a separate vertex visibility check. Neither box equality nor the central closure supplies that quotient or proves visibility.

## 01a27608-dde8-7373-bf45-2331d62b13ab at 2026-12-14T19:31:43.533321+00:00

Original text SHA256: 0321b1d1b72a84532a9a02852b36656b6c5613339387f094ee35dcb712a0a480

**The reduction works for the surviving \(A_1\) branches of L53 and L55.** The saved index is one in both cases, and the order-two ambient action is already the connected Weyl reflection. Thus there is no extra SO component to add to the torus integral.

**The pair-sum is a valid virtual test.** Every pair on distinct ambient planes remains independent on these two tori, so the sum is over an ambient signed-permutation-invariant set. Its coefficients have ambient coordinate bounds \(a_1\le1\); multiplying by the ten-vector, \(\operatorname{Res}(\mathbf{11}-\mathbf1)\), raises the bound to \(2\). If no branch of those honest tensor types pairs with \(U_+\), the Abel value of each corresponding harmonic series is zero. With \(K=0\), positivity then makes each series identically zero, so the polynomial virtual combination must vanish too.

**The highest surviving coefficients are positive.** Write \(\lambda(v_i)=1\) for the two retained signed weights. A numerator monomial of weight \(-m\) contributes at degree \(\lambda(m)\) exactly when \(m\) is in their nonnegative integer span. Weyl reflection and inversion let us work with nonnegative coordinates for the dominant \(\lambda\).

- **L53:** The maximal \((|\lambda_h|,|\lambda_z|)\) is \((3,2)\), from \((1,-1),(-1,2)\). The pair has determinant \(1\) and its cone contains the first quadrant. The leading determinant-times-Weyl monomial has weight \((-4,-6)\) and positive sign. Every strictly dominated direction gives lower degree, so the top coefficient cannot cancel.
- **L55:** The maximal directions are \((5/2,1/2)\) and \((5/4,3/4)\); all others are bounded coordinatewise by \((1,1/2)\). The character lattice is \(m_h+m_z\) even. For the first pair, \((0,2),(1,-3)\), this already gives integrality at the top. For the determinant-four pair, \((-1,3),(2,-2)\), the coefficients are \((m_h+m_z)/2\) and \((3m_h+m_z)/4\). If the top degree is half-integral, replacing the ten-vector weight \((-2,-2)\) by \((-1,-3)\) lowers it by exactly \(1/2\), makes the latter coefficient integral, and stays inside the cone. At that degree no determinant or Weyl factor can have moved off its leading term: the smallest such loss is \(1\). The six minus signs therefore still give a positive contribution, including at a tie between the two maximal directions.

This forces a pairing with a branch of a tensor type with \(a_1\le2\). For a fixed Clifford factor it gives a finite list of possible residual types by tensor adjunction, not a classification of admissible twists.

## 01a2760f-7911-7f93-8ca2-e52d18169f08 at 2026-12-14T19:38:49.171013+00:00

Original text SHA256: b0d04e1aeca6bc37ac438aff534a689f964cc48cf5ac4739fb0940b06e8701f7

**Local freeness: yes, with the generic ray.** Choose equivariant lifts of \(V\) using the locally finite global Spin module. Every finite set of independent lifts has a separating row minor that is a unit at \(\mathfrak m\). On the ray with indeterminate direction, the lift map is therefore injective, and the DIRAC-WALL multiplicity equality for \(K=0\) makes it surjective on each finite \(\tau\)-multiplicity space. Each vector uses only finitely many types, so this gives generic surjectivity and descends by field extension. Now write a local section as a finite fraction-linear combination of lifts. Its separating unit minor solves for the coefficients over \(T_{\mathfrak m}\) itself. That gives actual freeness, not just freeness of the completion.

**Infinite charged image: yes.** Over the generic-null DVR, lift each finite-rank residue map by factoring through a finite free module. Then \(Z_j=rA_j+E_j\) with \(E_j\) finite rank, and the projector polynomial can be evaluated in any fixed word order modulo the finite-rank ideal. It follows that \(uI-rP_{ii}(A)\) is finite rank, where \(u=p_i p^i\) is a DVR unit. But its reduction is \(\bar u I\). An integral finite-rank map cannot have infinite-rank reduction: any finite set of independent residue images lifts to fraction-field-independent images by clearing a dependence and making one coefficient a unit. Thus at least one central entry has infinite-rank null image. The ordinary wave can still be killed by all of them.

**L34: check the independent pairs as well as the parallel ones.** A same-direction parallel pair contributes \((k+1)t^k\), not just \(t^k\); the factor does not change its degree at infinity. An opposite pair gives \(t^{|k|}/(1-t^2)\). With four unit coroot speeds, both have degree at most \(H+6\), where \(H\) is the largest absolute coroot weight in \(U_+\). If the oriented L34 weights are two copies each of \((1,\pm1)\) and \((0,2)\), the \((3/2,1/2)\) functional gives an attainable positive degree at least \(10+3H/2\), with integrality from the even-sum lattice. The other incomparable direction, \((0,1)\), also needs a check: above \(H+6\) its cone contains the entire coroot slice, so the Weyl factor kills the slice sum. That completes the comparison for those weights; the parallel bound alone does not.

## 01a27614-db31-7931-91d5-1d5bfa9ba27c at 2026-12-14T19:44:17.007421+00:00

Original text SHA256: 425f2408632b45a6144bb8753bf056885d228e15894f8b34e8339c9d8e7c542f

**Confirmed. A regular Spin-equivariant orientation operator \(A\) with \(A^2=r\) is impossible for this paired character when \(K=0\).**

The linear jet anticommutes with \(A_0\), so it acts on \(W=\ker A_0/\operatorname{im}A_0\). The quadratic coefficients of \(A^2=r\) give the Clifford relations there: the terms involving the quadratic jet of \(A\) are \(A_0\)-boundaries. Thus \(W=(S\otimes Y_+)\oplus(S\otimes Y_-)\) for the two volume signs. On a unit ray, the trace of \(A/t\) on each finite \(D\)-multiplicity space is constant. It equals the trace of the linear jet on \(W\), because \(A_0\) identifies the two contractible pieces and the linear jet has opposite traces on them.

Choosing the volume sign to match \(\Delta\), the signed restriction is \(\Delta\operatorname{Res}(Y_+-Y_-)\). The paired Weyl multiplier is \(F\Delta/16\), and endpoint orthogonality contributes the additional factor \(1/2\). So your \(1/32\) normalization is correct. For the two integral tests only \(F_0\) contributes. In its saved \(\mathrm{SU}(2)^5\) expansion, a highest tuple \(m\) contributes sign \((-1)^{\sum m_i}\) to the trivial test. The vector test multiplies this by \(-4-\#\{i:m_i\ne0\}\), including the vector’s zero weight. The signed sums are \(4\) and \(15\) before that multiplier, giving
\[
d_{\mathbf1}=4,\qquad d_{\mathbf{11}}=-4(4)-15=-31.
\]

Both \(\mathbf1\) and \(\mathbf{11}\) occur in \(S^\vee\otimes S\), so these differences alone force at least \(4+31=35\) spinor copies in \(W\). But \(W\) is a subquotient of \(V\), whose spinor multiplicity is \(32\). Reversing the orientation flips both signs and leaves the contradiction intact.

This excludes lattices preserved by the **normalized** orientation square root. It does not force that operator to preserve a lattice stable only under the scaled central entries.

## 01a27616-4da7-7940-97a4-0192897f82a5 at 2026-12-14T19:45:53.125953+00:00

Original text SHA256: 4b27e37d59f61e607ace2960486ed2df9e522571edc895420e1a84c8a87c3241

**The extension works under \(K=0\) and the local-freeness result.** A finite-length polar image would force the signed harmonic series to terminate, but it has a fourth-order pole at \(t=-1\).

**Regularization.** Finite polar generators have finite support in the free lattice. Project onto the finitely many full \(G\)-isotypic summands containing that support. Then \(B=(1-P)A\) is regular at the generic null DVR, and hence at \(\mathfrak m\) once a fixed power of \(r\) clears the original denominator. The proof does not need the exponent to be four: the scaled volume expression supplies \(r^5\). The useful identity is
\[
B^2-rI=-rP-BPA.
\]
Its output lies in finitely many \(G\)-types because \(PV\) is finite-dimensional and \(B\) is regular. Along the ray, \(A\) and \(B\) agree on every \(D\)-type outside a finite set.

**Clifford repair.** Remove a finite sum of full \(G\)-types containing the defect output. There \(B_0^2=0\), and the projected first jets anticommute with \(B_0\). On cohomology their Clifford defects have finite-dimensional image, including the terms that pass through a deleted type between two first jets. Take the span of those images under ordered words of length at most eleven. It is finite-dimensional and stable: straightening any longer word introduces only shorter words applied to a defect image. The quotient is an exact Clifford module and changes only finitely many \(D\)-types. The two signed endpoints for \(H_n\) escape every finite set, while admissibility allows only finitely many \(H_n\) in either residual module, since each restricts with a trivial type. Thus \(d_n\) must eventually vanish.

**Pole check.** The value \(256\) can be checked without expanding the numerator. For the one-plane constant term, after extracting \(1/(1+t)\), the numerator at \(t=-1\) is \(2(-1)^m\) on exponent \(m\). The five factors cancel the \(32\) normalization, leaving \(F_0(-1,\ldots,-1)\). All sixteen chosen half-spin weights evaluate to \(i\) on that lift, so this is
\[
\frac{(1+i)^{16}+(1-i)^{16}}2=256.
\]
The pole is therefore genuine. The normalized orientation operator must have **infinite-length polar image** on any such visible lattice.
