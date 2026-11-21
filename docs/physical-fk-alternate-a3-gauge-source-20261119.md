# Local three-form gauge lift from an independent 352 source

19 November 2026. This is a separate construction for the three-form gauge arrow excluded in the [typed H/scale branch](physical-fk-dual-local-gauge-and-susy-boundary-20261119.md). It neither replaces the frozen source nor certifies a coupled physical F/K.

Start with a fundamental-spinor-valued two-form U. Define the target potential by applying the one-derivative contraction with Gamma and antisymmetrizing the vector labels. In the fixed normalization it is (-i/16) times the exterior contraction (D^{\mathsf T}\Gamma\wedge U). For a target two-form gauge parameter B, take the source variation (C^{-1} D B). The gamma bilinear in the resulting product of two D's is symmetric. Its Clifford bracket gives exactly (p\wedge B), with no exterior-D2 part. Direct exact arithmetic reproduces all 55 target parameter columns.

The primitive Clifford decomposition of U has dimensions 1,408, 320 and 32. The three projected variants on these representations have a rank-one unwanted exterior response. No individual variant gives the required nonzero gauge arrow. All three pairs admit normalized combinations in the tested projector family; the smallest pair is 320 plus 32, with coefficients (9/2,-25/3). The exact full 55-column check passes again with these two pieces alone.

A convenient compressed form uses an independent fundamental vector-spinor V, dimension 352, and takes (U=W V). Let (P_1,P_2) denote the degree-two Clifford projectors onto the 320 and 32 bands. The parent lift is
\[
\delta V = \tfrac12 T P_1 C^{-1} D B - \tfrac5{12} T P_2 C^{-1} D B.
\]
Applying W gives the two-component normalization above. This follows from the eigenvalues 9 and 20 of WT on those bands, and has also been checked on all 32 ordered derivative labels of the canary.

The cheapest pair in this ansatz requires a 320 **independent** of the existing metric and hook carrier, if the current metric and hook maps are left unchanged. The typed first-order kernel on the old carrier comprises only the vector diffeomorphisms, and the irreducible two-form parameter cannot map equivariantly into that vector. The added 32 alone does not suffice. Reusing the old 320 would therefore require a change to the metric/hook assembly, not just this lift.

This identifies a concrete alternate source for the missing undressed three-form gauge. Parent-level gauge-for-gauge relations, the independent gravitino arrow, the physical descendant, and Q-stability of the coupled source quotient remain to be determined. The scope is the displayed one-derivative projector family, not every possible parent construction.

[Exact receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/alternate-spinor-twoform-gauge-lift.json).

The [coupled follow-up](physical-fk-coupled-threeform-rarita-20261119.md) separates the isolated 352 lift from the larger source needed to lift the three-form and gravitino arrows together. It also records the remaining obstruction to the unchanged descendant.
