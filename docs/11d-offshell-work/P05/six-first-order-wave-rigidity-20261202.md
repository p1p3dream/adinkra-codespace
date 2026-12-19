# Can a wave-invisible change to the ordinary transformations save a boson-only completion?

**Conditional answer: no** on the full untilted signed sector, if the reduced maps are regular analytic symbols at zero momentum, descend through the unchanged ordinary gauges, and must agree with the archived arrows on all ordinary boson waves modulo the ordinary spinor gradient. This is stronger than demanding agreement at one wave and weaker than requiring identical transformations off shell. It tests the arrow from a bosonic input to the variation of a fermion. There are still no added fermions in the proposed completion.

### Constant and first-order rigidity

Set p7=0 and allow the five external momenta. Each independent old boson is a scalar, gauge vector or gauge two-form, with its usual independent wave polarizations. Each output spinor component is either gauge-free (internal vector-spinor slots) or is a vector modulo the gradient p times a spinor parameter (external Rarita slots). We allow completely arbitrary coefficients for each input/output flavor and charge; no Lorentz tensor ansatz or gamma-matrix truncation is made. Denote a difference from the archived transformation by Δ.

For a homogeneous map of degree zero or one, impose these **necessary linear tests**:

1. On a pure input gauge at an arbitrary external p, require Δ to be zero in a gauge-free output, or p∧Δ = 0 in a gradient-gauged output.
2. At a nonzero null p, impose the same condition on each scalar, transverse vector or transverse two-form wave. Since the ordinary quadratic fields decouple, each such wave is an allowed independent input. In five dimensions the screen has three spatial directions; for the two-form use their three wedges.

The checker uses integer covectors and polarizations. It takes ranks modulo 1009, bounding the characteristic-zero nullities from above. Constant maps have nullity zero for all six input/output types. For first-order maps the bounds are:

| Input | Gauge-free output | Gradient-gauged vector output |
|---|---:|---:|
| Scalar | 0 | 1 |
| Vector | 0 | 5 |
| Two-form | 0 | 10 |

Each nonzero bound is attained identically, over the rationals, by Δ(p)b = p L(b) for an arbitrary constant linear functional L on that input. These maps are pure output gauge at **every** momentum. Thus all the first-order changes vanish on the pre-Euler quotient, not just on the tested waves. A finite set of necessary equations suffices here because explicit universally valid solutions already exhaust the bounds. [Exact output](six-first-order-wave-rigidity-20261202.json) and [checker](../../../scripts/offshell11/p05_six_first_order_wave_rigidity.py).

### Why higher positive derivative orders do not fix the embedding

If wave agreement and gauge descent hold on all sufficiently small nonzero scalings of the respective rays, the degree-zero and degree-one Taylor terms satisfy those tests separately. On the pure time ray p=s e0, s>0, the gauge quotient is constant in s on that ray. The induced reduced arrows, divided by s, therefore approach the same eight maps used in the [Clifford embedding obstruction](six-full-signed-clifford-embedding-20261202.md). This does not take a quotient at the singular momentum p=0.

Solvability at s>0 still requires an injective collection of fermion maps into graded simple Clifford summands. The common scalar normalization of the eight simple arrows at s is absorbed in the unknown map X; it does not affect the rank test on the normalized reduced arrows. Near their limit an 80-column pivot minor of the concatenation stays nonzero, giving a continuous relation basis. The nonzero minors that bound the two simple-type map dimensions by 2 and 0 at the limit stay nonzero nearby. Consequently the maximal stacked fermionic rank there is at most 16, while 80 is required. No continuity assumption on a choice of simple-summand basis is needed.

**What this excludes:** Higher derivatives, dimensionful coefficients multiplying analytic corrections, or ordinary equation-proportional improvements alone do not reopen the boson-only route under these hypotheses. **What this does not exclude:** new fermionic components, changed gauge complexes, singular elimination, or comparisons only of spectra or only after a different wave identification. Matching a few sample momenta is not agreement on scaled rays. This is not a universal off-shell obstruction.

**Review and replay:** Independent proof and source inspection upheld the scaled-ray Taylor argument and the persistence of the rank bounds, conditional on the recorded modular ranks. The reviewer did not rerun the checker. For a null direction k, equality modulo gradient gauge can be tested by k∧Δ(sk)b=0 for all sufficiently small s>0; no analytic choice of compensating gauge parameter is needed. At timelike s the common Clifford normalization changes by √s, which is absorbed into the unconstrained component map for each s>0. No quotient at p=0 or continuity of the chosen simple-summand bases is assumed. A separate local replay matched the existing receipt byte for byte (SHA-256 `7a8e3229fada638f46def9f57135fcc48c5b92d78e0bda6a4e6262919e29eea1`).
