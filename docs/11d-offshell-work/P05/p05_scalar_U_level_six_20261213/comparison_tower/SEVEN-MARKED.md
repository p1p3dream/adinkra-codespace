# Two more mixed-top tests

Continue [the four-form test](SEVEN-46.md) from 71 undecided
seven-package supports, with exactly the same strict free-deletion
scope. All statements are necessary conditions, not constructions.

## Five prefixes 44,43,42,28,27

The top consists of t=x44>0 copies of G2, with possible vectors
and scalars. At the first descent only S, Z, V2=3311 occur; V2
has multiplicity t and comes only from G2 among the top channels.
On the indexed dual no pure G2 line can miss V2: otherwise its
three-letter image is zero by [FORM-TOPS](FORM-TOPS.md), and its
last descendant contradicts the head bound. This uses only that
one line, irrespective of other tops. Hence the entire V2 goes
to the indexed dual. Every pure forward G2 line is short.

On one such line all triples likewise vanish, so every two-letter
image vector is a cycle for a fixed unit q. Exactness puts its
preimage in W1. It is killed by every raising label: commute the
raising through X(q) and use injectivity of X(q) on the top.
Thus the preimages have only S,Z. Use the same torus-fixed q as
in FORM-TOPS. The weight (2,2,-2,-2) of G4 is unavailable in S,Z
on the sum-zero torus. So G4 is absent, and the signed-mask bound
of that proof gives at most 54 dimensions for the **whole**
two-letter image of this line.

But the first image of the line must contain a full Z: otherwise
the fixed-label injection would send 36 dimensions into 16.
Project the image of X(q) from the entire top onto this one Z.
By multiplicity one, all G2 copies together contribute at most 36
and all vector copies at most 9; the scalars contribute nothing.
By exactness on W1 the rank of X(q) restricted to the marked Z
is at least 128-36-9=83, greater than 54. This rules out all five.

## Two more: 44,43,42,30,29,28 and 45,44,43,30,29,28

In these lists G2 is present, and u0+u1 equals the total number
of V0 and V1 inputs. Thus both slots are tight by the loop
inequality. If the first species includes d top scalars, write
p for the total multiplicity of all nonscalar tops. The kernels
K0,D0 meet the scalar multiplicities trivially, by unit-label
injection. Their projections onto the other p copies annihilate
D1,K1 respectively through the invertible edge there. Therefore

    p+d = dim K0 + dim D0 <= 2p - dim K1 - dim D1 = p.

Hence d=0. Apply the [round-trip argument](SEVEN-46.md). At
Casimirs 8,14,18,20 the scaled triples (b00,b01,b11) are
(343,224,4312), (175,392,2200), (63,504,792), (7,560,88).
All four squared ratios are distinct. Both kernels split by
species and agree between slots 0 and 1 on each species.

On a pure G2 line in the indexed dual, V1 is mandatory. For the
V1 projector in S x G2 the [partial transpose](ten_hodge_exact.log)
has spectrum (-140,13,20)/63. Its partial trace is 128/36 > 5(20/63).
The five-hole argument therefore kills length 11 on a missing
line, impossible at m=14. Now both forward low slots vanish on
the G2 summand. The V2 projector alone cannot give the identity
symmetric part: its distance-two entry is nonzero.

For precision the three Johnson rows on two-subsets are obtained
by projecting onto constants, then centered one-axis incidences,
then the orthogonal remainder. They are
(1,1,1)/36, (14,5,-4)/63 and their complement
(1,0,0) minus the first two rows. In particular the last row at
distance two is 1/28. Transposing the spin slot flips only distance
one. No exploratory row elimination is used.

## Counts

[Column checks](ten_marked_form.rs) give t=x44 in the two prefixes
beginning 44 and t=x43 in the prefix beginning 45 (the constant
and vector coefficients are opposite, hence both zero). The
[control](ten_marked_control.log) checks 213 cone rays and all
four squared ratios. From 71 remove 5+2, leaving **64 pending**
in [this ledger](ten_marked_form.log). This is not an irreducibility
decision or a statement about specialized gauge cohomology.
