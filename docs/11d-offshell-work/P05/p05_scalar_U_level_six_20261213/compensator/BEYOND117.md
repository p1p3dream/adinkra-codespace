# A strict ordinary completion must exceed the size of the pinned carrier

In the [ordinary metric problem](../minimal_tower/edge641/PARENT.md),
the total generic field rank after gauge and before equations is at
least **1121 × 65536 = 73,465,856**. This excludes *every* inventory
up to the size of [the pinned carrier](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md),
even after reassigning the massive rotations. It does not prove existence
at the bound. It is not an upper bound on possible completions.

In particular we require algebraic Spin(11) covariance after complexification,
strict translation brackets on a finite module over the momentum ring local
at zero, ordinary positive Tor (vector + two-form + spinor, vector, scalar,
then zero), and the ordinary 583 as a Spin subspace of the origin fibre.
The comparison carrier is generically simple for the **joint** action on
its pinned family; its 256 states on the nonzero null orbit do not imply the
origin hypotheses. Its matched-image defect 329273 is not a field rank.

## The new interval

Reuse [the preceding window](WINDOW1058.md) through 1057. The disjoint
interval is 1058 through 1120 inclusive. Two independent character
implementations agree on [all 156 records](to117.log) and
[every exclusion count](to117_verify.log). They use the same necessary
preliminary cuts, not independent hypotheses. The first uses half-spin
character folding and integer intervals for the scalar; the other uses
the opposite chirality, complete branching subtraction and direct scalar
enumeration. Both use package index 7 for the exterior 210 in the records.

* The new 1120 is a single conjugate pair, impossible alone by
  [the support theorem](ADJACENT.md). A 945 still cannot pay for
  the 288 needed one step down. A 770 **can** now pay for a 288.
  But its transverse top 35 is 44 minus 9 by restriction to Spin(8).
  To cancel that negative nine needs a 320, since only the 54, 320,
  770 and 945 can reach this top, and the 945 is already out.
  The cost 770+320+288 exceeds 1120. All other preliminary cuts
  are unchanged. In particular the 320 exclusion precedes the
  singlet-top test. Only 54 and 288 supply the top and odd neighbour
  in that test, hence the sources one step down are precisely (d+c)S.
* Of 18 spinor-top records, six violate the [large-grade inequality](THREE-KERNELS.md):
  g2+g3+g4 = 3c + number of 120s + u < 4c. The other twelve have c=1,
  one grade 3 and at most one grade 1. As in WINDOW1058, the side
  losing 3 needs 124 and forces the opposite grade 1, impossible.
* Of 138 singlet-top records, 84 fail g3 ≥ 3d. The other 54 fail
  the following joint bound. There are no other records.

## The two channels must be counted together

Write Wj for the vertex layer at height m-j. Let L=X(S)W0 and
R=Yᵗ(S)W0* be the two first images inside W1 and its dual.
They are d spinors each. The quotient P=Ann(R)/L is e=c-d spinors.
The opposite quotient is its dual. Put L2=X(S)L, and similarly R2.
The projection argument in WINDOW1058 gives d copies of each skew
grade 2 and 3 in L2 and in R2, no grade 4.

On P take the two multiplicity maps induced by X to grades 3 and 4
in W2/L2. Their combined map is injective. Otherwise take a nonzero
spinor line losing both. Its grade 3 before reduction is in L2;
change its section by L to kill that component for every label,
using multiplicity one in S tensor S. This cannot change grade 4.
Project the first jet back onto the chosen line along L. The X(q)F(q)
term lands in L. The [profile minors](../minimal_tower/edge641/channels.log)
then force all of 012. The singlet projection kills L2, hence the
[singlet identity](../minimal_tower/edge641/END770.md) applies and
requires grade 3, a contradiction.

Thus each enlarged image contributes at least e **additional** slots
across grades 3 and 4. They add on opposite sides: Y kills Ann(R),
so X(S)Ann(R) is killed by Y, and the opposite enlarged image
annihilates X(S)W1 by anticommutation. The mixed map still factors
through X(S)W1 modulo this enlarged image and is the signed swap
on S tensor S for each top line. It contributes d of each grade.
Consequently, writing t and u for the exterior 210 and paired 252,

    g3+g4 = (d+c+t-u)+(c+u) ≥ 2(d+e)+2d = 2c+2d.

In particular t ≥ d. This is a bound on the sum of two ranks, not
a presumption that the same grade supplies the spare on both sides.

Sources: [search](to117.rs), [comparison](to117_verify.rs).
No wave, pairing, bracket sweep or physical address was recomputed.
