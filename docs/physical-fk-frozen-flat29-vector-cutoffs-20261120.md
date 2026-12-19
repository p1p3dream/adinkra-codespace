# Exact ordinary vector gauges in the PBW29 source cutoffs

20 November 2026. For the quadratic strict-flat target of doubled highest weight \((5,5,5,1,1)\), the degree-three frozen source contains **exactly 34** pure ordinary vector-gauge covariants. It cannot contain another pure vector-gauge column from a parameter at momentum degree three or above. The full momentum filtration is determined below.

## The lower symbol is injective on active coefficients

The [native literal vector identity](physical-fk-combined-PBW-source-assembly-20261119.md#exact-gauge-and-gauge-for-gauge) sends \(\xi\) to the metric gradient \(p\odot\xi\) and leaves the strict three-form unchanged. The uncontracted and contracted parts of its one-spinor derivative raise and lower exterior degree by one, respectively. The contraction adds one power of momentum. This uses the actual dual frame projection, not its primal transpose.

At the pinned nonzero null momentum the signed Clifford bracket \(B\) has rank 16, exactly. A lower-symbol frame input for each vector component lies in \(\operatorname{im}B\). With \(\eta=\operatorname{diag}(-1,1,\ldots,1)\), the literal raw frame matrix, up to an invertible scale and the vector-index normalization, is
\[
P_{vb}=11\delta_{vb}I-\eta_{bb}(\Gamma_b\Gamma_v)^{\mathsf T}.
\]
The [fixture replay](../scripts/fk/check_frozen_flat29_vector_cutoff.py) checks every pinned Clifford anticommutator and \(P^2=11P\). It constructs the \(352\times176\) matrix of \(P\) on \(V_{\rm vec}\otimes\operatorname{im}B\). Its selected 176-square minor has determinant **4 modulo 257**. Thus the projected lower frame symbol can vanish only when each raw contraction vanishes. Covariance transports this implication to the dense nonzero null orbit.

All active contractions vanish only on the exterior algebra of the 16 radical generators. In particular, no nonzero parameter of exterior degree greater than 16 can have zero lower symbol. This argument concerns a single literal gauge arrow; it does not assert anything about adding a different curvature-invisible shift to that arrow.

## Consequence for the cutoff

In this homogeneous comparison a vector parameter of momentum degree \(d\) has exterior degree \(29-2d\). A source cut off at momentum degree \(D\) has metric degree at most \(D+1\), since the frame-to-metric operator is of first spinor order and the scale contribution is algebraic. Injectivity of \(p\odot\xi\) at nonzero \(p\) therefore forbids a vector parameter with \(d>D\). At \(d=D\le6\), the exterior degree is at least 17. The injective lower symbol forbids this top degree too: it would give a nonzero frame input at degree \(D+1\).

All parameter degrees below \(D\) do fit. The Weyl character count applied to the homogeneous harmonic momenta and exterior spinor powers gives parameter multiplicities \(0,4,30,110,212,251\) at degrees zero through five. Consequently the pure vector-gauge dimensions in source cutoffs one through six are
\[
0,\quad4,\quad34,\quad144,\quad356,\quad607.
\]
The symmetric gradient makes these images independent. In particular the previously known 34 columns at cutoff three exhaust the pure vector-gauge intersection. The gap between this count and the modular literal nullity of 48 cannot be explained by adding more pure ordinary vector parameters at that cutoff. It is not a count of the full characteristic-zero kernel or an independent off-shell matter gauge arrow.

[Exact signed fixture, minor and character-count receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat29-quadratic-target-20261120/ordinary-vector-cutoff-seal.json).

## The higher cutoffs

Beginning at \(D=7\), the exterior degree of the top tested parameter can be at most 16, so the lower symbol alone no longer gives the dimension argument. The [complete weight check](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat29-quadratic-target-20261120/ordinary-vector-cutoff-complete.json) reconstructs the actual Cartan bracket and the pinned momentum from the signed fixture. All 16 radical spin generators have the same boost weight \(-1\). At the cyclic anchor the required weight is the target generator weight shifted by \(-2D\) in that coordinate.

The exterior character of the radical, tensored with the vector carrier, has no coefficient at that anchor weight for any \(7\le D\le14\) with exterior degree \(29-2D\). The test also explicitly imposes the vanishing scale condition. Thus none of these parameter degrees can be clipped into the source by a zero lower symbol. No parameter exterior degree is possible past 14. The exact pure-vector dimensions at cutoffs seven, eight and nine are **787, 857 and 866**; the last count stays constant thereafter.
