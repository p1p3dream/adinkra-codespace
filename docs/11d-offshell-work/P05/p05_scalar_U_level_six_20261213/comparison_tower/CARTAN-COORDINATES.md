# Which second-order operators actually need the Cartan quartic?

Continue [HEIGHT42](HEIGHT42.md), with the same germ, strict
homogeneous maps and raw row conventions. This is a restriction on
possible maps, not an assertion that any surviving map works.

## A minimal coordinate test

In the two double types meeting the Cartan slot, the anchors of
[double.log](double.log) have the following exact interpretation:

| output | through 17160 only | through 28314 only | 17160 coefficient relative to row 1 |
|---|---|---|---|
| 4224 | 0:1 | 1:8 | y-8x |
| 36960 | 0:1 | 1:-1 | y+x |

Indeed write x0 for spin mask 31 and b for the highest bivector
polynomial. In the compact five-mode basis one can take

    b = (3)(31) - (7)(27) + (11)(23) - (15)(19).

Each parenthesized integer is a spinor variable. The three nontrivial
simple raises move 3 to 2, move 4 to 3, and add 4, in zero-based
indices. The two signs in each
cancellation are opposite. The weight is (2,2,0,0,0) doubled and
there is no vector relation of this weight. Thus x0² b and x0⁴
are in the pure 17160 and 28314 respectively by [PLANE](PLANE.md).

The two anchors on a distinguished letter and one of these quartics
read as follows [integer reader](anchors.rs), [log](anchors.log):

| output | x0⁴, letter; pair | x0² b, letter; pair |
|---|---|---|
| 4224 | 0; (960,0) | 28; (-240,30) |
| 36960 | 1; (120,0) | 29; (-30,-30) |

The two coefficient projections have multiplicity one in each case,
1144 has neither output and there is no quintic ambiguity. Thus the
two nonzero tests determine the exact lines, not just necessary
conditions on two entries. In particular the singular 4224 line
1:8 is pure Cartan; it is not the 0:1 line of the common end cube.

## The other Cartan incidences

The only single types touching 28314 are 274560, 302016 and 137280.
The first two are pure Cartan. The third can be taken through either
28314 or 17160. Indeed multiplication from spinor times 17160 onto
the 137280 quintic is nonzero on x0 times x0² b. Its composite
with D3 and the extra letter is nonzero by the positive-letter test
of [ORDER2](ORDER2.md). In the quintic projection of D4 D3 the
1144 cannot contribute, so the route through 28314 is its negative
in the multiplication frame. The relation is an operator identity
at all momenta. In particular seeing 137280 alone does not require
the Cartan route.

It follows that a nonzero free image would require 274560, 302016,
or some row with **x nonzero** in these two double types.
This statement uses the complete inventory and the exclusions in
HEIGHT42. It is invariant under choosing different equivalent lists
of outputs.

## If 274560 is included

By [TWO-FLIPS](TWO-FLIPS.md), its kernel equals ker G for the full
Cartan differential G. Kernel calculations on the cubic cover may
therefore replace it by G. On this kernel all further Cartan terms,
including 137280, vanish. In particular any additional 4224 or
36960 subspace is now just a binary choice: omit it if the last
column of the first table vanishes identically there, otherwise
include the 17160 row. This removes continuous parameters, not
the need to test the remaining rows.

If the remaining outputs are all pure 1144 contractions or absent,
the joint image cannot be free. Its isomorphism type is that of
im G plus the pure 1144 image by disjointness of the cubic sources
[SLOTS4](SLOTS4.md); im G is nonfree. This includes any number of
additional Cartan rows. More generally with or without 274560, any
collection consisting entirely of separate pure Cartan and pure 1144
blocks, with at least one nonzero pure 1144 contraction, fails by the
same direct-summand argument on the 1144 side. No implication from
a single nonfree projected image is used.
