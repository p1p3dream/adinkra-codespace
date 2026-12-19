# A free deletion requires at least six massive types

In the strict, Spin(11)-equivariant [free quotient test](FREE-DELETION.md),
a nonzero quotient C of the incoming module N, free at the momentum
origin, must use **at least six** distinct massive Spin(10) types in
its Clifford multiplicity space, pairing the two last signs as before.
Work in characteristic zero. No homogeneity of C or of the map is
assumed. This is a support bound on a possible deletion, not a verdict
on all reductions, and not a wave dimension.

[TOP-FOUR](TOP-FOUR.md), [FIVE-MIXED](FIVE-MIXED.md),
[FORM-TOPS](FORM-TOPS.md) and [THREE-FACE](THREE-FACE.md) leave
(45,44,28,27,8) and (45,44,28,27,18). Both have the transfers of
[FOUR-BRIDGE](FOUR-BRIDGE.md). We use **only** the chain

    20 -> 64 -> 84 -> 70 -> 35

there. In particular this argument does not require a claim about
tilted complements in FIVE-FACE, or an invertibility claim about
the separate path via 45. Here all five numbers are Spin(6) names
on the maximum four-coordinate face, of common multiplicity t>0.

## A seven-letter ceiling

Use a Spin(11)-equivariant lift of the vertex head in M=C/mC.
It generates by exterior words, and is a quotient of Gamma_3.
Let M[l] denote the **image** of all words of length l on that
lift. These are invariant subspaces, not assumed to be disjoint.
An l-letter word has first coordinate at most 3+l.

In the three-coordinate convention the top height is 22.
Consider the indexed dual starting on Sym^2 A times the five-vector
(with dual labels understood), whose extremal fourth-coordinate
piece contains the indicated 84. By FOUR-BRIDGE the transposed
action of the +1 charges, lowering indexed height by one, kills
the symmetric cube. The label is a three-space times a four-spinor.
The +3 letters have dimension four. Every negative-height letter
can be moved to act first on this dual top, so is zero, and there
are no height-zero letters for this convention.

At most four +1 letters can act. Indeed on two symmetric base
indices and five or more letter indices from the three-space,
at least three indices coincide in each basis evaluation. Call
that value a. With both base indices a this vanishes by the
cube relation with one remaining a. With one, polarize it to
replace the base pair a,b and letter a by the base pair a,a
and letter b with coefficient -1/2. With neither, replace
the base pair b,c and letter a by minus the two terms with
base pairs a,b and a,c and complementary letter c or b.
There are still two a letters. All spectator spin indices stay
fixed; moving a chosen letter to the base and back uses exterior
anticommutation. Hence all these evaluations vanish. At most
four +3 letters can act as well. Eight letters would evaluate
only on an even-height head, absent here. Equivalently the 84
has even first coordinate and the head only odd coordinates.
Thus M[l] has no projection to the 84 for l>7.

## The 20 can occur only at length five

Read the maximum four-coordinate face. A copy of 20 in M[l]
forces a copy in 64 in M[l+1], then in 84 in M[l+2], by the
two invertible multiplicity maps. The isotypic projections
preserve these images by reductivity. Hence l<=5. Its highest
weight (8,8,4,4,0) requires l>=5. In particular **all** copies
of 20 must be supplied at length five. The same first-coordinate
bound excludes the 64 (highest first coordinate 9) from M[4].

## An integer witness forces the arrow 6 -> 20

At that highest weight every head term has first two coordinates
3,3 and every charge has +1,+1. The remaining three axes give
Spin(7) with spinor S of dimension eight. The full available
source is a quotient of

    exterior^5 S tensor Sym^3 S.

Indeed the head is a quotient of the symmetric spinor cube and
the removed vector times spinor cannot reach 3,3. Even if the
actual head is smaller we can precompose with the full source.

On weight (4,4,0) this source has 18 monomials. Any functional
reading a highest 20 output kills all 23 simple lowering rows
from the adjacent higher weights. The first simple root here
preserves four-height and raises within the SL(4) block, the
second would come from height 25, and the short root raises
the last coordinate where 20 is a singlet. Equivalently this
is the highest component of a B5 copy: negative roots outside
the Levi strictly drop height. Thus lowerings cannot contribute.

These rows have rank 17. Appending the single input

    (e0 wedge e1 wedge e2 wedge e3 wedge e7) tensor e7^3

raises it to 18. Bits from low to high give signs on axes 3,
4,5, set for plus. [Elimination](ten_five_corner.rs) gives
[the ranks](ten_five_corner.log) by integer reduction with
exterior replacement signs and a short-root annihilation sign.
[Independent determinant](ten_corner_det.rs) enumerates missing
letters instead, uses the minuscule basis with unit simple
steps, and selects rows in reverse order. The change of short-root
sign is a rephasing by (-1)^(d(d-1)/2) on degree d in three modes.
The [18-square determinant](ten_corner_det.log) is **-62208**
by integer Bareiss elimination. A repeated-row mutation gives zero.
The modular step only picks rows. The [Weyl check](ten_length_cap.rs)
independently gives [multiplicity one](ten_length_cap.log).

Consequently the single input spans the highest output on
multiplicities (in fact t<=1). Its e0 letter has four-height
zero: its signs are +,+,-,-,-. Move it to act last. The previous
vector has four-height 24 and length four. Only 6 or 64 can
feed the 20 by such a charge, and 64 is absent there by length.
Thus the 6 -> 20 multiplicity map is onto, hence invertible.

## Incompatible return

Use the same fixed unit six-vector v and highest doublet label
as in FOUR-BRIDGE. In Spin(5) type 00 only 1 and 20 (singlets
of Spin(3)) and 6 (doublet) occur. The arrow 6 -> 20 is nonzero
on this restriction: v times v has nonzero symmetric traceless
projection. Exactness gives

    6_low -> (1,20) -> 6_high.

Projection of the first arrow to 20 is invertible. Thus the
restriction of the second arrow to 1 is invertible too: a kernel
there would be in the image of the first arrow with zero 20
component. The dimensions on multiplicities agree.

But 1 has four-height 24 and cannot occur at length <=3.
The head has four-height at most 12 and the three largest
distinct-letter contributions are 4,4,2. Now the joint transfers
1 -> 6 -> 20 give a nonzero 20 at length at least six, contrary
to the length-five result. These transfers use the two doublet
weights, or isotypic projections of joint charge images, **not**
the square of a single exterior generator. This excludes both lists.

The next support size is six. No inference about larger supports,
a global action or all strict off-shell realizations is made.
