# P04 old-three-form to W320 source and restricted cross, 2026-11-01

## Scoped result

Let `U0,U1,U2` be the three independently typed degree-one Lorentz-equivariant maps from the old three-form and a charge spinor into the gamma-traceless vector-spinor `W320`, with the `P320` normalization fixed by the pinned gamma matrices. On the old three-form gauge image `A3 = p wedge Lambda2`, the restriction of these three maps has exact rank two and unique kernel

\[
U_{\rm null}=U_0+3U_2.
\]

At `p=e0`, all `45 x 32 x 352 = 506,880` source cells were checked; every `U_null` cell vanishes. A two-row minor is `1056`, so the restriction rank is exactly two. Lorentz covariance and polynomiality extend the zero identity from the open timelike orbit to all momenta. This is a **source-level** old-gauge factorization, not yet a compatible enlarged gauge chain.

On all 633,600 transverse cells of the old spatial-three-form quotient to auxiliary form1 copy0 at `p=e0`, the archived `six_FB` cross numerator equals `-1/24` times the same `X0(11 P320 U_null)` numerator. The old cross has 14,336 nonzero cells. Thus the earlier equal-charge rank-eight old-A3 cross remnant is reachable by a gauge-null W320 source in this restricted block. The raw numerator relation is stated deliberately: `six_FB` and `11 P320` have different conventional divisors, so a coefficient for the complete transformation law requires a separate normalization join.

The [primary cross receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_w320_form1_cross_v1.json) has SHA-256 `1a52cbab188abcdecda1086e69ee400f0b67d94a76a901a4c7cd365f8cfb2143`; the [gauge-kernel receipt](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_w320_gauge_null_v1.json) has SHA-256 `d0c61f8ec6cdd94e6f80f777b1d6cd55f37e57be4cc905f62cd494f646ada60c`. An [independent pinned-gamma replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_w320_gauge_cross_independent_v1.json), SHA-256 `1c238cee863af0ff48538e433c61bb0fb93962ef7d2dd4be6d3e277dd219d42f`, reconstructs both complete cell sets, the rank/minor, ratio and mutations.

## Boundaries and next equation

This does not establish the return old-A3/form1 cross, other auxiliary copies, auxiliary-to-auxiliary closure, a complete gauge-chain lift, or irreducibility. A [bounded reverse slice](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_w320_reverse_slice_v1.json), SHA-256 `253b0a15f3751ececf690a3a6f03808facb75a52a1cdb917b3f1838f1063b5d3`, shows that the naive inherited return ansatz `BF_old|W320` composed with `P320 Y_form1` is not a scalar multiple of the old `BF_old Y_form1` on one charge pair: 56 cells have old value zero but projected value nonzero, with a nonzero two-row minor. An [independent all-cell replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_w320_reverse_slice_independent_v1.json), SHA-256 `0ac6a38d2dbfc9aec7a24129b5363a6a4392606fccbdb631a5eb88f505745d0c`, checks that bounded conclusion. Other W320-to-A3 Clebsch maps and other new fermions remain open. This is not a no-go for the full return block.

Separately, the form3-only gauge-return determinant is **not** a full-gauge obstruction. The archived ten-copy solution cancels it across irreps, as documented in the [restricted-gauge clarification](direct-splitting-p04-restricted-gauge-return-clarification-20261101.md). The genuinely missing equations are the enlarged old-boson-to-auxiliary and auxiliary-to-auxiliary closure blocks with new fermions, followed by the full gauge quotient.

## Subsequent source-level repair

The form1-only W320 gauge leak above is not an obstruction once form3 and hook2 auxiliary sources are admitted. The explicit [three-term gauge-null source](direct-splitting-p04-w320-gauge-safe-reverse-source-20261101.md) has a nonzero selected reverse-cross response and vanishes on every archived old-fermion gauge input at `p=e0`. This does not complete the return blocks or off-shell closure.
