# Price of the 120 alternative, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and result

Sol turn 01a2756f-7585-73d1-ac95-b626d86e4136 passed
[WAVE120](WAVE120.md) as an existence argument, not an explicit
lattice or a physical interpolation. In particular the singlet
gives a subquotient, not a socle assertion. With the added
point-supported fields the new summand is saturated of rank zero,
its full-rank complement is not saturated, and the construction
fails local indecomposability. The review did not assume either
value of the geometric multiplicity m.

Here is a further necessary price, separate from that review.
For any finite covariant field module with generic Spin(10)
character m U × 120, m = 1 or 2, the gauge jump d is at least
**4290 m** and dim K(field) at least **7007 m**. K denotes the
kernel at zero of all regular component rows. Under an equation
with zero intrinsic kernel or ordinary 583 character at zero,
dim K(target) is also at least **7007 m**. For the direct sum
with point-supported fields in WAVE120 the field jump is at least
4290 m + 583 by applying the first inequality before the addition.

## B. Upstream trace and proof

Use doubled orthogonal weights. On a general non-null line
[GAUGE-JUMP](GAUGE-JUMP.md) gives the relation image R of
dimension d as the difference of the vertex character restricted
to Spin(10) and the generic character. R embeds in K(field)
restricted to Spin(10) by [visibility](INVISIBLE117.md). Its
first-coordinate 10 slice is a Spin(8) module. On the generic
side height 10 gives m copies of the 28 only: U has a trivial
top line at 8 and the ten-vector exterior cube has top height
2 with transverse exterior square of the eight-vector.

On the vertex side this slice extends to Spin(9). Each constituent
giving a 28 also gives a nontrivial Spin(8) constituent other than
28. Indeed by interlacing in **undoubled** coordinates, to contain
(1,1,0,0) the highest weight must be (a,1,c,0), a >= 1,
c = 0 or 1. When c = 0 it also gives (1,0,0,0); when c = 1
it also gives (1,1,1,0). Branching is multiplicity free per
constituent. Hence R, and therefore K(field), need at least m
nontrivial Spin(8) summands other than 28 at that height,
counting multiplicity.

For R use D5, for K use B5. Only integral weights reach height
10. Here are the relevant Weyl dimension minima:

| highest doubled first coordinate | D5 | B5 |
|---|---:|---:|
| 10, with nonzero second coordinate | 12870 | 21945 |
| 12 | 4290 | 7007 |
| at least 14 | 9438 | 16445 |

For fixed first coordinate the logarithm of the Weyl product
is concave on the ordered simplex (make the D5 last sign positive
by symmetry). Its minimum is at a vertex. When the second coordinate
is constrained to be >= 2, the vertices have second coordinate 2 or
the full first coordinate, with subsequent entries a prefix at that
level and the rest zero. The cut minima at 10 also lower bound
the corresponding cut at 12: increase the first coordinate for
the 2-prefix vertices, or scale the whole weight for the full
prefix. For heights >= 14 scale down to 14. These monotonicities
follow directly from the positive-root factors.

Thus a single constituent with second coordinate positive or
height >= 14 already costs more than twice the stated unit price.
A symmetric harmonic tensor of height 10 supplies only a trivial
top. One of height 12 supplies at height 10 exactly one transverse
vector: in a degree-six monomial five positive-axis factors leave
one transverse slot, and traces cannot reach this height. This
restricts to one nontrivial eight-vector also in the B5 case.
So at least m of these are needed in the remaining case. All B5
constituents counted have first coordinate >= 10 and therefore
map injectively on the field kernel-of-observations side to
K(target) by [NONFREE117](NONFREE117.md): the ordinary 583 has
no such constituent.

## C. Check

[Integer reader](ten_wave120_cost.rs), [output](ten_wave120_cost.log).
Uses the same Weyl product as ten_jump.rs. The cut rows list only
the 2-prefix vertices; also use the four non-scalar simplex
vertices printed on the next row. The independent [wave character
check](ten_wave120.log) concerns a different assertion. Neither
calculation evaluates a physical panel.
