# Scalar leading degree five: cubic compatibility of the joint system

**Both leading directions lift through order three**, i.e. modulo the
fourth power of the momentum ideal. This is about G+D in the ordinary
comparison, not the earlier scalar-generator intersection. The
[quadratic result](GD-QUADRATIC.md) supplies solutions through order two.

For a partial solution let (g,d) be the order-three errors in G and D.
The new unknown is at theta 11; g,d are at 10,9. The Cartan
differential squares to zero at every momentum, so the lowest remaining
order satisfies d4(0) g=0. Here d4 is the NEXT Cartan differential;
there is no corresponding premise on the second error d.

Decompose cubic polynomials into the harmonic cubic and p² times
the vector. Use characteristic zero. On each, the exact image of
F0=(G0,D0) on invariants is the **whole kernel of (d4(0),0)**:

| harmonic degree | target G | target D | next rank | joint rank |
|---|---:|---:|---:|---:|
| 1 | 1 | 2 | 0 | 3 |
| 3 | 6 | 8 | 2 | 12 |

Thus the apparent deficit 15 against 17 is forced by two identities.
Every actual cubic error can be removed without changing the first
three terms. This result says nothing about fourth or higher orders
or existence of the required free image.

## Reduction to two extreme arguments

Let U be the coefficient representation, Hk the harmonic polynomial
type of degree k. A covariant U* tensor Hk -> exterior^t theta
is determined by its value v on a lowest vector of U* and a highest
vector of Hk. Indeed the positive root algebra applied to the pair
spans the first factor times that highest vector. Lowering then gives
the rest, by induction subtracting the action on the first factor.
So v has weight -highest(U) + (2k,0,0,0,0) in doubled coordinates.
E0 kills v since the first two coordinates of highest(U) agree;
F1,F2,F3,F4 kill v since these annihilate both factors. Here index
zero is the first long simple root. We need only these necessary
conditions and a dimension match, not sufficiency by assumption.

For B3 and B4 the last four coordinates agree, for I3 the last
three agree. The corresponding determinant-one swaps fix v (zero
weight on each of these strings and killed by lowering). Use signed
orbits, including exterior reorder signs. All computed nullities
equal the known invariant dimensions: the [symmetric counts](gd_harmonic.log)
minus the [vector counts](gd_jetprice.log) for H3, vector counts
alone for H1. Here H3 denotes harmonic degree three, not cohomology.

| source, theta | k=1 | k=3 |
|---|---:|---:|
| B3,11 | 4 | 13 |
| I3,9 | 3 | 12 |
| B4,10 | 1 | 6 |

Thus unit elimination at 2147483647 lifts these solutions to the
actual characteristic-zero covariants. All constraints, swaps and
the extreme-argument evaluation can be used over the local integers:
the map from constrained v to each tested output entry uses only
raising words on v and the cubic frame with unit pivot denominators.
The raising words never act on the harmonic highest argument.
For the next Cartan differential just contract at letter 31.

## Handling the large block without a larger cap

[B3 at 11](gd_h3.rs) has [rank 2](gd_h3_10.log) and
[rank 11](gd_h3_30.log) in the joint output. The attempted full
I3 blocks at 11 hit the sparse bound ([one](gd_h3_11.log),
[three](gd_h3_31.log)). Neither cap is a zero or used in any rank.
Instead [take I3 at 9](gd_short.rs) and wedge with the Spin-invariant
two-form, sum on i=0..15 of (-1)^popcount(i AND 21) theta_i theta_(31-i).
The code checks all ten simple actions on this form. Thus these are
genuine columns at 11 even without computing the full I3 space.
[Short log](gd_short.log): largest block 11448771 updates, below
15000000. The [next-map calculation](gd_h3_syzygy.rs) supplies
the independent [rank-two upper-bound witness](gd_sy.log).

The [join](gd_hjoin.rs) transposes the selected detector rows by
wedges followed by reversed simple words. The [minors](gd_hjoin.log)
use just one added I column each. G rows are labelled by the input
mask before removal of bit 31; its sign is positive at degree 11.
The [check](gd_hcheck.rs) substitutes the saved banks, checks
independence, evaluates the selected entries by forward words and
reversed signed contractions, and pivots from the other end. It
shares the cubic frame. Both [ordered determinants](gd_hcheck.log)
match, 2147481703 and 1019544695 respectively, and omitting D
destroys both. These lower bounds and d4 G0=0 force equality.

Rust 2021, optimized, overflow checks. Arguments for the three generators:
k, sector (0 for B, 1 for I), fresh path. Join and verifier take
the directory of the [six saved banks](gd-cubic-banks.sha256).
