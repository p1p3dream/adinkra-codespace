# A gauge-only obstruction without an equation convention

Use the finite, linear, Spin-covariant setting and saturated-subfamily
criterion of [INVISIBLE117](INVISIBLE117.md). The conclusion here
needs **no outgoing map at all**. In particular it still holds when
the equation object is nonfree or specified only away from the vertex.

For the field module M modulo genuine gauge, put

    d = dim(M/mM) - rank M.

This is exactly the loss of rank of any incoming matrix between
unrestricted finite component slots, from generic momentum to zero.
A reducible gauge presentation, extra constant unit pairs, and arbitrary
higher jets are allowed. Assume nonzero generic field rank.

* If d < 210, there are proper invariant saturated polynomial
  submodules of intermediate generic rank. This applies in particular
  to the ordinary gauge and arbitrary auxiliary slots with no
  additional rank loss.
* For the specific [single117 inventory](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
  one must have **d >= 42,966**. This bound is separate from, not
  additive to, the invisible-class bound 66,781.
  The latter counts kernel directions of all component rows, not
  independent incoming gauges.

## Proof of the first statement

As in the visibility lemma take an equivariant minimal free cover
P over the completion, with P0=M/mM and relations G inside mP.
On a formal line p=t u, u a unit vector, the relation **image**
over the Laurent field is a Spin(10)-module of dimension d. Indeed
right exactness gives the specialized quotient and the generic rank
is attained: rotate the direction, or take a generic direction before
rotating. Covariance makes this true for every unit direction.
If d < 210, no Spin(10) constituent has doubled first coordinate
at least 6, by the table below. Therefore along any line transverse
to the chosen height plane, all relation images have weights at most
5. In particular, the vertex generator space has exactly the generic
characters in heights >= 6, by restriction to a full rank torus.

Here is the necessary check on **longitudinal** derivatives. Let
B be the Spin(11)-stable vector space of first homogeneous parts
of elements of G, a space of linear maps on the vector representation
with values in P0. For b in B, b(u) has no height above 5 for any
transverse unit u: extract the coefficient of t on that line.
For a Lie algebra element A mixing u and the height plane,

    b(Au) = A b(u) - (A.b)(u).

The second term has height at most 5 since A.b belongs to B;
the first has height at most 7 since these rotations shift height
by at most two. Such Au span the height plane. Thus **all** linear
relations have output height at most 7. This argument does not
assume that the gauge image is a bundle at zero.

Now m=n+8 >= 8 in the notation of INVISIBLE117. Its top two
heights and all higher ones agree with the generic character, and
the projected first-order bracket is exact on the top. If the
massive multiplicity lacked height n-1, the same L,R argument gives
a contradiction: R L=0, the transverse derivatives send ker L
onto im R by each gamma, and the longitudinal squares force the
top lowering injective for each unit label and the top raising
onto. Hence both parities occur. The two polynomial volume kernels
of INVISIBLE117, with generic intersection if needed, give the
asserted submodules. This is not a regular idempotent claim.

The [ordinary gauge](../../p05_117_origin_ordinary_comparator_20261209/README.md)
has d = 11 + 45 + 32 = 88: at nonzero generic p these are the
symmetric gradient, p wedge on two-forms (choose two of the ten
complementary directions), and spinor gradient ranks. All vanish
at zero. The same d holds for the [ordinary incoming parent](OPPOSITE.md)
by cancellation of unit pairs. It is unchanged by removing a
momentum-free quotient with kernel preserved on base change, in
particular by [GLOBAL731](GLOBAL731.md). Thus neither starting
nor ending a sequence of such removals at this gauge jump can
give saturated irreducibility.

## The 117 price

The [cyclic-copy result](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
uses exactly one copy each of the two geometric 560s with doubled
weights (3,3,1,1,+1) and (3,3,1,1,-1), not the ambient table of
different eigenvalues. Thus n=3 and height 2 is absent because all
weights of these two types are odd. In particular there is **no**
additional U(8) times multiplicity(2) at height 10 in INVISIBLE117.

On the line, the same negative Spin(9) coefficients at 11 and
10 force the relation image itself to have both heights: otherwise
the corresponding vertex slice would have to equal that impossible
character. Moreover the D5 character of the relation image is
invariant under the last sign flip. It is the difference between
the restriction of P0 and the generic field. The former extends
to B5. The latter is a product of the sign-paired inventory with
the full exterior character on one half-spinor; the sign flip
replaces that half-spinor by its dual and does not change its
full exterior character since the determinant is trivial.
Consequently a spinorial constituent reaching 11 has a distinct
partner of the same dimension. The integral constituent reaching
10 is additional. This gives 2 times 20592 plus 1782.

## Exact minima

The same simplex argument as for B5 works for D5 after making
the last coordinate nonnegative by the outer symmetry. Use only
the difference and sum positive roots. Here are the minima by
first coordinate and parity, from all five simplex vertices in
[ten_jump.rs](ten_jump.rs) and its [output](ten_jump.log).

| smallest first coordinate | minimum D5 dimension |
|---:|---:|
| 6 | 210 |
| 7 | 2640 |
| 10 | 1782 |
| 11 | 20592 |

The minima are nondecreasing within each parity along the five
vertex rays, by the Weyl factors. No large module matrix, rank
probe or specialization of a selected nonfree target enters here.
