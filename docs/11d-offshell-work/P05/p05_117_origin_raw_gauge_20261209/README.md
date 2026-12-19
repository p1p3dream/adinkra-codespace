# Standalone 117: raw gauge at the vertex

The original ambient ideal has a literal vertex complex. The archived changed Cartan pullback does not specify a raw vertex complex for the standalone 117. The prolonged matched symbol has a different, intrinsic vertex map.

## Specialization

* The lambda coefficient ideal I=ker(A→B_Cartan) is momentum independent. In each finite bidegree its coefficient sequence splits over the ground field before tensoring with the momentum ring. The original differential specializes to λ∂θ at zero. This is the **ambient** ideal complex, not the selected cyclic 117 or its raw gauge.
* The actual pinned raw complex is J^g={(a,l):πa=f(l)}, d_J=(d_A,d_L). With a coefficient splitting σ, the differential on I⊕L has cross term d_Aσf−σf d_L. At δ=0 on the trait, the relative d_L vanishes, but its parameters may still produce ideal boundaries via this cross term. The proof that the ideal field quotient injects into the changed field quotient before reduction uses injectivity of d_L; it is not a proof of injection on the fibre.
* The pinned δ=0 is the nonzero null vector k, not zero momentum. Each transported raw chart inverts s_i with s_i²=p·ℓ_i, so no such ring maps to the vertex residue field. The off-null contraction also uses inverse normal powers. The cocycle descends J³/im(d_J²), not a strict raw complex. The archived 140 protected fields and 39 contracted directions and the ordinary first-jet representation blocks do not give vertex raw ranks.
* The strict equation sheaf descends and prolongs as an embedded submodule S of the ambient ideal coefficient module I⁴. Its map D from the prolonged field quotient E has a canonical residue map. Neither the embedding into I⁴ nor injectivity of D need survive tensoring with the vertex residue field κ.

## Smallest useful finite rank inputs

Let R be the ambient eleven-variable vertex local ring and Y=D(E). In the common I⁴ coordinates, the prior finite model needs an annihilator T of the **specific** generic strict image and a readout Z of the missing 256 coordinates of its reduction relative to the **actual**, not saturated, generic null image. Clear denominators and take syzygies of T and the block matrix [[T,0],[Ztilde,−δI]]. Projection to I⁴ gives S and Y; D is their inclusion. Cancel local unit pivots before reducing the resulting comparison between minimal generator spaces.

Right exactness gives coker(D⊗κ)=C⊗κ. Using the authenticated μ(C)=731105, the intrinsic residue rank is μ(S)−731105 and its kernel dimension is μ(Y)−μ(S)+731105. Those two minimal generator counts suffice for these dimensions. The failure of injectivity is measured by the image of Tor₁(C,κ)→E⊗κ. The finite colength 329273 is a separate number and does not determine these two counts.

For **literal raw** ranks one needs a specified vertex-local prequotient F₃, actual incoming F₂→F₃ and strict outgoing F₃→F₄ in the same frame, with a quotient comparison coker(G)→E certified including its kernel and cokernel at the vertex. The finite missing rank input is just their constant blocks G(0), H(0) once the presentation and frame are bound. If modules have relations, include constant relation blocks R₂,R₃,R₄, which the arrows must preserve, and verify HG=0 modulo R₄. Then the literal rank formula is

    raw_h3 = dim(free field coordinates) - rank([R3 G])
             - rank([R4 H]) + rank(R4)

with every rank taken on the constant blocks. If the target is taken inside the ambient I⁴ fibre, also supply the constant embedding comparison; its kernel is not known to vanish.

As a control, appending R¹¹→R→0 with incoming row (p₁,…,p₁₁) leaves the field quotient unchanged on the puncture and its reflexive prolongation unchanged, but adds one literal vertex cohomology class. This is not a competing physical carrier. It shows why punctured quotient descent and multiplicities cannot recover an unbound raw vertex presentation.

No physical data or panel was evaluated.
