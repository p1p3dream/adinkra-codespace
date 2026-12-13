# Second-normal compact character preflight

The active labels carry the actual B4 spin weights (±1,±1,±1,±1) in doubled orthogonal coordinates, each once. The Rust control enumerates each subset of size k in these sixteen distinct weight lines. Its exact alternation extracts highest multiplicity as the coefficient of λ+ρ in the character times the signed Weyl denominator, using all 384 signed permutations and doubled ρ=(7,5,3,1). A separate implementation reflects every shifted weight to the dominant chamber with its sign, discards singulars, and recovers the same decomposition. Exact Weyl dimensions re-sum to binom(16,k).

| k | trivial | 44 = Sym²₀(9) | Sym⁴₀(9) | Complete decomposition by dimension |
|---|---:|---:|---:|---|
| 0 | 1 | 0 | 0 | 1 |
| 1 | 0 | 0 | 0 | 16 |
| 2 | 0 | 0 | 0 | 36 + 84 |
| 3 | 0 | 0 | 0 | 128 + 432 |
| 4 | 0 | 1 | 0 | 44 + 126 + 231 + 495 + 924 |

These are actual character multiplicities, not declarations based on weight presence. Highest weights and all checks are in exact.log.

## Scope at the second normal

If the same actual post-embedding raw count law survives, for order two write d−u=2k and k+u+n=2, with d down, u up, k input normal degree and n independent scalar order. Then d+u=2(2−n)≤4. Each mixed theta rail adds at most one active SΠ factor, whose fourfold products reduce to Clifford degrees ≤4 (with Π on odd degrees). Any same-letter corrections and scalar/Euler insertions must be included in that filtration before applying this preflight. An actual direction-dependent embedding, projection, or extra jet outside the count law is a separate gate.

For common-frame compact covariance and dependence only on a single fixed-radius axis, even angular degree ≤4 decomposes into harmonics 0,2,4 on the orbit. In the filtered left image harmonic 4 is absent; harmonic 2 first becomes allowed with rank-one multiplicity, from degree four. Thus there can be one genuine axis-STF channel, besides the common scalar, and the first-normal scalar proof does not automatically extend. This is a permitted coefficient only: it can still vanish for the actual substitution, from additional Ward constraints or cancellations, and no physical occurrence is inferred. Since the 44 is nontrivial, its compact average and invariant sector traces vanish. Equal normalized sector traces therefore do not test the allowed second-order fixed-axis contrast. A nonzero targeted grade-four projection or a signed trace-free matrix contrast is the appropriate next diagnostic, once the filtration and frames are independently bound.

Reproduce with rustc --edition=2021 -O check.rs -o check and ./check. No physical reads or earlier jet replays.
