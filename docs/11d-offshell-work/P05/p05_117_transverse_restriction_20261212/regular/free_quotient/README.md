# A vertex test for nonsplit quotients of the selected 117 pair

**Decision.** A simultaneous quotient of the selected matched fields and equations, surjective through zero momentum and preserving the punctured wave by the induced comparison, cannot have free fields if its equation module is reflexive. This is already an obstruction before checking charges. It is not a theorem against quotients of arbitrary raw fields.

## Contract

Work over the regular local ring A of the eleven momenta at zero, maximal ideal m, in the characteristic-zero setting of the [matched extension](../../../p05_117_matched_origin_extension_review_20261208.md). Write U for its punctured spectrum. Use the actual reflexive terms E,S with injective equation D. Write W for the pushforward from U of the wave cokernel, C for the actual matched cokernel, and L=W/C. The [verified thresholds](../../../p05_117_vertex_exact_thresholds_20261209/README.md) give C ⊂ W and length(L)=329273. The ordinary 583 at zero and 256 polarizations at nonzero null momentum are not this length.

Consider a commutative diagram with exact rows

    0 → E → S → C → 0
        f↓  g↓  h↓
    0 → F → T → N → 0.

We ask for h to be an isomorphism on U, not just equal state counts. A quotient by an acyclic kernel pair on U gives this if the term maps there are surjective. Require T reflexive. An injective lower arrow follows already from generic injectivity if F is torsion-free. A strict proposal must additionally descend all 32 charges and identify its kernel as actual gauge. Acyclicity alone need not mean gauge.

## The obstruction

If g is onto, so is h. Its kernel is supported at m, hence zero because C embeds in W, which has no vertex sections. Thus N=C. Since T is reflexive, depth T ≥ 2. The boundary injects

    0 ≠ H¹_m(C) = L ↪ H²_m(F).

Here H¹_m(C)=L follows by applying local cohomology to C ⊂ W with W of depth at least two. Also H⁰_m(F)=H¹_m(F)=0 by the same exact sequence for the lower row. Thus depth F = 2 and projective dimension F = 9. In particular its minimal number of generators at zero exceeds its generic rank. In any finite free presentation with n field generators and generic quotient rank r, every (n−r)-minor of the relation matrix vanishes at zero. No massive minor scan is required. In fact the argument did not need surjectivity of f.

## What if only fields are a literal quotient?

If F is free (even depth ≥ 3 suffices), depth N ≥ 2 by the depth lemma. Thus N identifies uniquely with W via h on U and extension of sections. In this identification h is the inclusion C ⊂ W. Consequently coker(g) surjects onto L; if f is onto, then

    coker(g) ≅ L.

Indeed, lift any element of T whose image in W belongs to C using S; its difference lies in F and can be removed using E. Therefore a free field quotient with reflexive equations must **miss** equation generators at zero. With f surjective it misses exactly 2882 generators on the residue fibre, not 329273. The latter is the total length across four layers. By the [layer table](../../../p05_117_vertex_exact_thresholds_20261209/layers.json), m⁴ kills coker(g) but m³ does not. This order is for this forced cokernel, not the splitting class of the ambient pure-spinor representation.

This explains why replacing a quotient equation image by its reflexive hull is a substantive change at the vertex. A nonreflexive equation quotient, a map defined only on the puncture, or a new presentation with free raw fields and gauge relations requires its own test. Free raw potentials do not imply a free gauge quotient. Nothing here changes the [pinned quotient](../quotient/README.md), the ordinary +2 versus raw −4 convention, or proves strict off-shell closure.
