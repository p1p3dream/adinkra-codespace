# When does the raw vertex field cohomology equal the intrinsic matched kernel?

Use the ambient local momentum ring A at the vertex, its maximal ideal m, and residue field k. Write a subscript k for tensor product over A with k. The intrinsic matched symbol is D:E→S between the specified reflexive prolongations. A raw common-frame construction is a complex F₂ --G→ F₃ --H→ P (with the actual module relations incorporated). The conclusion here concerns literal H³(F• tensor k), not H³(F•) tensor k and not a new physical carrier.

## 1. Exact comparison after the incoming presentation is fixed

Suppose the actual comparison q:F₃→E identifies coker(G) with E over the vertex local ring, not merely on its puncture. Then right exactness gives

    F₂,k → F₃,k --q_k→ E_k → 0.

This holds without any flatness of F₂, F₃, or E. Moreover H G=0 makes a unique factorization H=barH q with barH:E→P. Consequently

    H³(F• tensor k) ≅ ker(barH_k : E_k→P_k)

through q_k; there is no independent incoming presentation correction once the quotient and actual arrows are fixed. A comparison identifying the right-exact sequence only on the fibre suffices for this conclusion on the fibre. A punctured presentation is insufficient, since a cokernel supported at the vertex can remain invisible there.

If P=S and H=Dq, equality with ker(D_k) is forced, even if D loses rank on specialization. More generally suppose H=jDq for an equation comparison j:S→P. There is an exact sequence

    0 → ker D_k → H³(F• tensor k) → im D_k ∩ ker j_k → 0.

The last arrow is D_k, not j_k. Thus a fibre-monic equation comparison suffices, but is stronger than needed: only injectivity on im D_k is required. If j is an ambient embedding, identify S with its image in P. The exact obstruction, including the actual D-image, is

    im D_k ∩ ker j_k
      ≅ (D(E) ∩ mP)/(D(E) ∩ mS).

Equivalently, equality holds iff D(E) ∩ mP ⊆ mS. For the short exact sequence 0→S→P→P/S→0, the whole kernel of j_k is the connecting image of Tor₁^A(P/S,k). If P is flat, this map from Tor₁ is injective. Merely torsion-free P/S, a saturated embedded target, or a closed equation identity does not kill the connecting image. A locally split inclusion or a flat quotient does.

There is a converse-direction test if the known comparison is instead c:P→S with c barH=D. In that case raw H³ embeds in ker D_k and the quotient is im(barH_k) ∩ ker c_k. Extra outgoing constraints in directions invisible to c can remove intrinsic classes. These two formulas specify which comparison and which direction must be checked.

## 2. What uniqueness does and does not mean

Fix the actual target S and the field identification q. If the descended outgoing map barH matches the specified punctured symbol D* on the puncture in these fixed identifications, then barH=D: the difference has image supported at the vertex, and S is torsion-free over the ambient domain. For existence and uniqueness of the modules and compatible maps, the archived reflexive prolongation identifies E,S with the direct images of their punctured bundles. The same argument extends an isomorphism and its inverse, so fixed reflexive extensions of isomorphic punctured diagrams are globally isomorphic. If the field identifications themselves differ by automorphisms this gives an isomorphic kernel, not necessarily the identical subspace of a prechosen E_k.

The same uniqueness applies to an embedding into a fixed torsion-free P if its actual punctured embedded map is fixed. In particular two saturated embedded submodules of P with the same generic vector subspace are equal: both are the intersection of that subspace with P. Thus a putative counterexample cannot retain the literal punctured ambient map and then merely change a reflexive embedded target at the vertex. But fixing the abstract target S, or fixing only coker(G)=E, is not the same as fixing that embedded map. In the absence of actual compatibility with D, the coker condition does not determine H or its vertex kernel.

## 3. Saturated ambient embeddings can change literal H³

Take A=k[p₁,…,p_n]_(p) with n≥2 and δ a nonzero quadratic in m (the ordinary null quadratic works). Let E=S=A² and

    D = diag(1, δ),        B = diag(δ, 1).

Then DB=BD=δ, coker D=A/(δ), and ker D_k is the second axis of E_k. This is an algebraic model with the same structural matched identities, not a second standalone physical carrier. Fix F₃=A³, F₂=A, G(1)=e₃, and q the projection onto the first two coordinates. In both constructions coker G is literally E.

Use the same free ambient P=A⊗(V⊕k f₁⊕k f₂), with V the vector coordinates, and choose two different equation embeddings:

    j₀(e₁)=f₁,         j₀(e₂)=f₂;
    j₁(e₁)=Σ p_i v_i,   j₁(e₂)=f₂.

Take H_a=j_a Dq. Both images are free, saturated submodules of P and subbundles on the puncture. For j₁, saturation follows because the p_i have greatest common divisor one: a rational multiple of the vector (p_i) with every coordinate in A has no denominator. On a punctured stalk at least one p_i is a unit. These embeddings are equivariant under the usual orthogonal momentum action, identifying V with its dual by the metric, and with scalar E and S. An outgoing equation-closure arrow taken to be zero witnesses closedness of both images; that condition alone makes no distinction.

Yet H₀,k has rank one and H₁,k has rank zero. The two raw H³ dimensions are one and two, although the global coker G, intrinsic symbol D, and intrinsic coker D coincide. The difference is one class in D(E)∩mP not in mS. The embedded maps really differ already on the puncture; this does not contradict uniqueness of one fixed punctured ambient embedding.

## 4. Vertex-supported summands and preservation of the full quotient

Appending a pure field/gauge summand G':F₂'→F₃' with zero cokernel cannot change raw H³ as long as outgoing arrows respect the quotient. Surjectivity of G' remains true after tensoring, so the whole specialized extra field summand is incoming image. In contrast appending A^n→A by the row (p_i) adds k to the global cokernel. It is invisible on the puncture and can alter raw H³, but it is not a counterexample preserving the actual coker G=E.

A new equation summand does not change coker G. An unused degree-four summand has no H³ effect. Adding a vertex-supported target summand T and an outgoing component can remove classes if permitted to change the global diagram. For example keep E, S, D, q and take P'=S⊕k. Let

    barH(e₁-coordinate, e₂-coordinate) = (D(e), e₂-coordinate mod m).

Projection to S recovers D and the second component is invisible on the puncture. At the vertex this extra row removes the second-axis kernel class, so raw H³=0. The extra row does not factor through D, since δ∈m; thus this construction is excluded if one requires H=jDq with the intrinsic strict target. It is also not a strict torsion-free embedded equation presentation in the original ambient coefficient bundle. If an added row has form L D, it annihilates ker D_k, so it cannot remove an intrinsic class, although it can remove excess from a nonsaturated-on-the-fibre ambient test.

Finally, targeting only the image Y=D(E) is not the same as targeting S: the factor E→Y is an isomorphism, so its intrinsic residue kernel is zero. Such a target change erases the matched cokernel even on the nonzero null cone. It is not an allowed substitution of ambient frame when the matched target is part of the data.

## 5. Exact remaining gate for the archived standalone complex

The [matched-origin extension](../p05_117_matched_origin_extension_review_20261208.md) fixes the reflexive pair and its symbol. The [raw-gauge audit](../p05_117_origin_raw_gauge_20261209/README.md) does not yet identify a literal vertex common-frame raw complex with that pair. A sufficient certificate consists of:

1. The actual vertex-local incoming presentation identifying coker G with E, or its right-exact fibre comparison.
2. The actual outgoing comparison inducing D into the fixed S. If the evaluated raw target is an ambient P, also certify that no nonzero class of im D_k is killed by S_k→P_k, equivalently the displayed m-intersection test.
3. If only a quotient P→S is supplied, verify that the raw outgoing map imposes no extra residue row on ker D_k.

Once these are checked, an intrinsic calculation of ker D_k is a calculation of literal raw H³. Neither a punctured rank nor the defect of the reflexive wave module replaces any comparison. No physical coefficient was replayed.
