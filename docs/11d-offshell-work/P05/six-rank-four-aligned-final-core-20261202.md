# Fixed c=0 rank four: the original (1,1) graph stratum is excluded

The last case has nonzero aligned common middle, outer rank one over its kernel, equal-zero TN deviations, and two active full slots with collinear middle-to-outer responses. The [single-slot and transverse tests](p05_doublet_carrier_rank4_aligned_outer_one_zero_profiles-20261202.md) leave four graph points and two signs. The physical generators can be taken to be the signed outer row w and the pure physical middle row m, but their TN additions have not been set to zero. The common two-plane of outer probes ρ contains the response line h of w. We do not pin ρ or assume it is the previously excluded profile response plane.

## A common pair of representatives for every ρ

Let A,B be the two corrected TN outer maps, of size 6 by 4 each, on the first tensor. In partner order the second tensor exchanges these maps. For every graph point and sign the eight rows of the following matrix are independent over its graph coefficient field:

    [ A  B ]
    [ h  0 ]
    [ 0  h ]

Thus a TN shift can change an arbitrary prescribed pair of outer readouts to a pair in span(h), uniquely. Fix the graph-to-middle offsets using w in its active slot; check the other slot with the same offset. Apply the eight-square solve separately to w and m. This gives two literal representatives w*,m* with both corrected outer-channel readouts in h on the first side. The checker verifies the same property on the partner, for each channel, without identifying h with the full probe plane. The middle-channel outer reads are h (with the partner sign) on w*, and zero on m*.

Why these fixed rows belong to **every** candidate: reducing the eight-square isomorphism further modulo ρ gives a surjection from TN onto two copies of the two-dimensional outer quotient. Its kernel is therefore two-dimensional. It contains the candidate TN intersection Q and hence equals Q. Subtract either canonical row from any candidate lift of the same physical row. Its middle graph and prescribed middle probes cancel, and its two corrected outer readouts lie in ρ, so the TN difference belongs to Q. This proves that the candidate contains the fixed two-space C = span(w*,m*). It also explains why choosing representatives in h did not constrain ρ or discard a shift.

## Original rank-one conditions on C are inconsistent

On the three channel copies of C, every augmented row is determined by its scalar graph amplitude and its outer coefficient along h. The middle probes factor through the graph, as required on this equal-zero branch. The literal mismatch has rank two on these six coordinates on either side, giving a four-dimensional kernel per side. Restricting the original core to these smaller kernels cannot increase its rank.

Let X be the shared inverse metric on C divided by four, and allow its four entries a,b,c,d to vary independently over the complex numbers. For each side, subtract its fixed baseline Gram from diag(X,2X,X) and compress to its own four-dimensional kernel, using the correct adjoint. Every two-minor of each resulting four-square must vanish. For each sign and each graph factor, the 72 two-minors together with the graph polynomial have reduced Gröbner basis **[1]** over the Gaussian rationals. There is no X, even before imposing Hermiticity or nonsingularity. The irreducible quadratic graph polynomial has two real roots so conjugation in the baseline fixes the graph coordinate; the exact calculation covers both embeddings.

[Exact checker](../../../scripts/offshell11/p05_six_rank_four_aligned_final_core.py) · [Canonical shifts and unit-ideal receipts](six-rank-four-aligned-final-core-20261202.json).

**Scope.** This excludes all eight signed cases and hence the final equal-zero branch. Together with the [equal-nonzero lift obstruction](p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no-20261202.md), [unequal-deviation obstruction](six-rank-four-outer-one-mixed-core-no-20261202.md), and archived outer-rank and zero-middle exclusions, no fixed-return full-visible rank-four candidate has original graph ranks (1,1). The original graph pairs (1,2), (2,1), (2,2) remain open; no conclusion here applies to other returns or all of rank four.
