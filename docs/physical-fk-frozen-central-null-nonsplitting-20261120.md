# Central nonsplitting of the frozen physical shell quotient

20 November 2026. The [selected normal torsion sequence](physical-fk-frozen-selected-equation-torsion-extension-20261120.md) does **not** split over the polynomial mass shell, even if a section is allowed to ignore Lorentz covariance and the right superderivative action. It also does not split at the vertex local ring or its completion. It splits locally at every nonzero null point but has no single section on the whole punctured cone. These statements use the unchanged strict source and do not supply an independent off-shell gauge arrow.

Let \(S=k[p_0,\ldots,p_{10}]\), \(q=p^2\), and \(R=S/(q)\). Write \(F\) for the actual ordinary curvature extraction, \(E\) for the selected equation operator, \(C_f=\operatorname{coker} f\), and \(X[q]=\operatorname{Ann}_X(q)\). The existing torsion results give the exact sequence of finite \(R\)-modules
\[
0\longrightarrow C_F[q]\longrightarrow C_{EF}[q]\longrightarrow\mathcal T\longrightarrow0.
\]
The target \(\mathcal T\) is the full polynomial-shell physical curvature module. Its top PBW volume coefficient identifies it with the independent ordinary Einstein, Maxwell and Rarita curvature modules \(\mathcal M_h\oplus\mathcal M_A\oplus\mathcal M_v\).

## 1. A hypothetical central section would choose ordinary potentials

Use the actual source presentation
\[
C_{EF}[q]\simeq \ker(EF\bmod q)/\operatorname{im}(\ker F\to H/qH).
\]
Every regular polynomial element of \(\ker F\) has **zero literal three-form and gravitino**, not merely zero matter curvature. Therefore the two literal potential readouts descend to this quotient. Taking their top-volume coefficients commutes with the two ordinary momentum curls. The top coefficient is Lorentz equivariant: Lorentz reordering of a PBW derivative word produces the same exterior degree or lower degrees, and the determinant of the spin representation is one.

Pull back the displayed sequence to the pure Maxwell summand. The top three-form gives a map of extensions to
\[
0\longrightarrow I_A\longrightarrow P_A^{\mathrm{Euler}}
 \xrightarrow{\ p\wedge\ }\mathcal M_A\longrightarrow0,
\]
where \(I_A\) is the ordinary form-gradient image and \(P_A^{\mathrm{Euler}}\) is the independent ordinary Maxwell potential kernel. The map is the identity on \(\mathcal M_A\), and the left map sends \(C_F[q]\) into \(I_A\) by ordinary polynomial target exactness. Equivalently the ordinary extension is the pushout of the restricted frozen extension by this left map. A central section of the frozen sequence would give a polynomial central-linear choice of ordinary Maxwell potential. The pure Rarita summand gives an independent pushout witness in exactly the same way, using the descended literal gravitino.

## 2. Reductivity rules out even a noncovariant polynomial choice

Work over the algebraic closure of characteristic zero. The complex spin group is reductive. The polynomial modules in these sequences have rational, locally finite spin actions with the corresponding action on the momentum ring. For finite equivariant modules \(M,P\), the action on \(\operatorname{Hom}_R(M,P)\) by conjugation is again locally finite: choose finitely many module generators for \(M\), include them in a finite-dimensional spin-stable subspace \(W\), and restrict a map to \(W\). This is an equivariant injection into \(\operatorname{Hom}_k(W,P)\), which is locally finite. Thus if a map lifts an invariant target morphism, its finite-dimensional orbit span contains an invariant lift, by complete reducibility. No averaging of arbitrary functions of momentum or assumption of homogeneity of the original section is needed.

Apply this to an alleged ordinary polynomial section. An invariant lift would be Lorentz equivariant and would specialize at a nonzero null point to a section equivariant for its stabilizer. The ordinary curvature and potential kernels at that point are the numerical fibre kernels because the ranks are constant on the punctured cone. The [literal little-group calculation](physical-fk-ordinary-null-little-extensions-20261119.md) shows that all null-translation invariant Euler potentials are ordinary pure gauge, in all three sectors. But null translations act trivially on the physical quotient. A section of a nonzero physical class is therefore impossible.

For example, write a Maxwell representative as \(A_\perp+p\wedge B+p\wedge n\wedge v\) in the null coframe \((p,n,e_i)\). Invariance under the \(i\)-th little translation would require \(\iota_i A_\perp=e_i\wedge v\). The first term has no \(e_i\)-leg and the second always does. All 84 independent transverse three-form directions are excluded.

Consequently the frozen sequence is centrally nonsplit globally. Moreover a section on the **whole** punctured cone would still give a global free-potential-valued morphism on the pure Maxwell summand there. Applying this morphism to each polynomial curvature section and extending its ordinary potential coordinates across the normal codimension-ten vertex gives a polynomial section, again impossible. This does not contradict a different local choice on each momentum chart.

As a module over the affine ring, the frozen extension class is nonzero in \(\operatorname{Ext}^1_R(\mathcal T,C_F[q])\) and vanishes at every localization off the vertex because \(\mathcal T\) is locally free there. Its cyclic submodule is supported at the vertex, hence its class remains nonzero in the local ring. Faithful flatness of completion and flat base change of Ext for these finite modules give nonsplitting at the completed vertex as well. This proves finite-length vertex support of the affine extension obstruction, not that the sequence has a single split on the entire punctured cone. A section of any higher \(q^n\) torsion sequence would land in its simple \(q\)-torsion, so the nonsplitting also holds at every \(n\).

## 3. Exact annihilators for the independent ordinary extensions

Put \(\mathfrak m=(p)\subset R\). The ordinary potential-to-physical-curvature extension classes have the following sharp annihilator ideals:

| Ordinary sector | Annihilator of the extension class |
|---|---|
| Maxwell three-form | \(\mathfrak m\) |
| Rarita-Schwinger spinor one-form | \(\mathfrak m\) |
| Einstein symmetric metric | \(\mathfrak m^2\) |

The exterior statement follows from the polynomial identity
\[
(p\wedge)\iota_u+\iota_u(p\wedge)=p(u)I.
\]
For a closed curvature \(G\), its contraction \(\iota_u G\) is an exact polynomial potential for \(p(u)G\). Thus every linear momentum kills each of the two exterior extension classes. They are nonzero by the invariant-lift argument, so the annihilator is precisely \(\mathfrak m\). In particular the selected extension is detected by ordinary pushouts already of this simple vertex order.

The same homotopy in both Riemann pairs gives a symmetric metric potential for \(p(u)p(v)\mathsf R\): take the pairwise contraction and symmetrize the two receiving indices, using interchange symmetry of \(\mathsf R\). This kills the Einstein class by \(\mathfrak m^2\).

To show sharpness, suppose that all linear momenta killed the Einstein class. Choose polynomial lifts of multiplication by each coordinate and combine them into a lift on \(V\otimes_k\mathcal M_h\). The map \((u,\mathsf R)\mapsto p(u)\mathsf R\) is equivariant, so the invariant-lift argument would give an equivariant such lift. Evaluate at the null covector \(p\) and use the null coframe above. If \(w\) is a transverse tracefree metric, Spin(9) forces the lift of \((n,w)\) to be \(w\) and the lift of \((p,w)\) to be zero: the vector-parameter gauge representation has no copy of the 44. The first null-translation equation then forces the lift of \((e_i,w)\) to be \(-p\odot w(e_i,-)\). Acting by the \(j\)-th translation on this gives \(-w_{ij}p\odot p\), whereas translating the input gives a multiple of \((p,w)\), whose lift is zero. This is impossible. The annihilator is invariant, and the linear momentum representation is irreducible, so no nonzero linear momentum can kill the Einstein class. Together with the quadratic homotopy this proves the exact ideal \(\mathfrak m^2\).

The [exact receipt](../results/fk_eq40_20261031/physical-fk-frozen-central-null-nonsplitting-20261120/sealed.json) binds the literal source and target seals, independently checks all 44 transverse metric basis tensors against the second null-translation response, and replays the exterior contractions. This obstruction is distinct from the absence of independent ordinary matter gauge arrows and from irreducibility of a different off-shell construction.

## 4. The frozen extension is killed by the eighth origin power

The earlier [supported transport](physical-fk-frozen-null-supported-lift-bound-20261119.md) constructed a **linear operator** from the reference selected curvature fibre into the actual frozen source, supported in radical exterior degrees 15 and 16. The [eighth-power estimate](physical-fk-frozen-null-high-active-lift-bound-20261119.md) clears its transported poles on a null chart \(a=p\cdot n_*=t^2\). This is more than pointwise reachability of individual elements: multiplying the transported operator by \(a^8\) gives one polynomial central-linear map on the full curvature module whose composite with \(F\) is multiplication by \(a^8\). Its source values solve the selected equations by polynomial continuation. Passing to the actual presentation of \(C_{EF}[q]\) therefore lifts the multiplication map and proves that \(a^8\) annihilates the extension class in Ext.

There is a finer bound on each ordinary top-volume summand. The inverse transport on the external Einstein, Maxwell and Rarita slots has pole at most \(t^{-4},t^{-2},t^{-3}\), respectively. For a reference frame term of radical degree \(r\), active degree \(j\), and \(s\) shear columns, the verified exterior exponent is bounded below by \(r-j-2\min(s,8)\). Centre equivariance in the Rarita summand requires \(r+j\) even, because both the receiving top Rarita slot and the external frame are spinorial. The restricted exterior minimum is \(-8\), giving a forward frame pole \(t^{-11}\) after adding its external degrees. For the even Maxwell and Einstein summands the forward bound is \(t^{-12}\). The reference section commutes with the Spin centre, so the transported operators descend from \(t\) to \(a\).

| Restriction of the actual frozen extension | Forward pole in \(t\) | Inverse pole in \(t\) | Annihilating ideal |
|---|---:|---:|---|
| Einstein | 12 | 4 | \(\mathfrak m^8\) |
| Maxwell | 12 | 2 | \(\mathfrak m^7\) |
| Rarita | 11 | 3 | \(\mathfrak m^7\) |

Covariance lets \(a\) range over all null chart forms. Their \(d\)-th powers span \(R_d\) by the harmonic apolar argument, so the chart bounds give the indicated ideals globally. The affine annihilator of the **full** extension is itself an invariant ideal. Over the algebraic closure, the graded pieces of the null coordinate ring are the pairwise inequivalent irreducible tracefree symmetric tensors of highest weights \(d\omega_1\). An invariant ideal is therefore a sum of whole such pieces, and multiplication by linear momenta propagates every included piece to all larger degrees. Thus the exact annihilator is \(\mathfrak m^d\) for a single integer **\(1\le d\le8\)**. This assertion descends to the original field. Its exponent within the interval remains open. The same annihilator holds for the extension at every normal order, because a lift of a multiplication map from the simple-support target always lands in the submodule killed by \(q\).

[Exact supported-pole receipt](../results/fk_eq40_20261031/physical-fk-frozen-central-null-nonsplitting-20261120/pole-bound-sealed.json).
