# At least three massive types, with no multiplicity cutoff

**Claim.** Under the [ordinary metric vertex hypotheses](../minimal_tower/edge641/PARENT.md)
the generic field quotient needs at least three distinct Spin(10) types
on the multiplicity side, even grouping outer conjugates. No number of
repeated copies of two types suffices. This is a restriction on generic
support, not a regular splitting at null momentum or a no-go theorem for
local indecomposability modulo gauge.

## Contract and character reduction

Work over characteristic zero after complexification, locally at zero
in the eleven momentum variables. M is finite of positive generic rank,
Spin(11)-covariant, with all 32 strict translation brackets on M itself
(after dividing by the actual gauge image). Require the positive Tor
groups at zero to be 11+55+32, 11, 1, then zero. Require the ordinary
583 = 1+65+165+32+320 inside W = M/mM as a spin subspace. These are
extra hypotheses, not consequences of a 256-state wave. There is no
restriction on parent generators, a kinetic form or stability of the 583.

By the [resolution Euler identity](../minimal_tower/COMPONENTS.md),

    W = lift(S N) + 55 + 32 + 1,

where S is the 65536-dimensional Clifford simple, N the genuine massive
multiplicity and lift inverts restriction on outer-invariant characters.
At a generic non-null momentum S is the exterior algebra of a half-spinor,
and reversing the line pairs the two chiralities. In restriction to Spin(10),
W has at least two singlets (the scalar and one in the traceless symmetric
tensor 65). Only one comes from the three corrections. Thus S N has an
invariant. At least one orbit x of N must come from the dual of S.
There are [15 possibilities](../mixed/sieve.log), independently recovered
by [shifted D5 folding](simple_parent.rs). For each, the [one-type
witness](simple_parent.log) has a negative lift row outside 55,32,1.

For a second orbit y let n be its doubled first coordinate. If n > 8,
only y reaches the top height n+8: x cannot pass 16. As in the
[interlacing and alternant proof](../first_slice/README.md), a single
outer orbit there has to restrict from Spin(9), forcing the remaining
coordinates all zero for n even and all one up to last sign for n odd.
For n ≥ 12 the signed row at n+6 (even) or n+5 (odd) is negative per copy
and is unreachable by x or the corrections. This proves the cutoff, rather
than assuming a limit on dimensions. There are 182 dominant absolute-tail
labels through n=8 and one each at 9,10,11.

Let a,b be the positive multiplicities of x,y. Outside 55,32,1 each row
of the lift must be nonnegative, strictly positive at 65,165,320.
For each of 15 times 184 ordered choices, discard a negative entry with
no positive partner, then intersect rational bounds on b/a. We can
ignore even the conditions on 55,32,1 for this necessary screen.
[Short-root fold](support.rs) and [inverse branching](support_audit.rs)
agree: [eight pairs](support.log) clear the initial sign check and
[only one](support_audit.log) can supply the three mandatory rows:

    x = (1,1,1,1,1) up to last sign, the two 16s;
    y = (3,1,1,1,1) up to last sign, the two 144s.
    (65,165,320) multiplicities = (2b-a, a-b, b).

Thus 1/2 < b/a < 1. This remaining possibility is not just a small-rank
question. We exclude it uniformly below.

## A transverse obstruction at arbitrary multiplicity

Write V for the 16-spinor of transverse Spin(9), G_r for exterior power r
of the nine-vector. The top two doubled heights are

    W11 = V tensor C,  dim C=b,
    W10 = b copies of V tensor V = b copies of (1+9+36+84+126).

Indeed S has faces 1,V at 8,7. The two 144s together have V at 3,
and N has no height 2. The characters on the common torus determine
these transverse decompositions.

Let X lower and Y raise at the vertex. For a fixed unit label q in V,
at heights 9 through 11 we have X(q)H(q)+H(q)X(q)=I. Here H is linear
in q and equivariant, of height +1. Lift the charge linearly to the
minimal free cover and differentiate its square along the matching
null momentum direction with Q(q)^2=t. One can choose the lift on first
jets equivariantly by reductivity (lift the map on the free generators
modulo the square of the maximal ideal). The linear error takes values
in the image of the linearized first relations, supported at absolute
heights ≤4 by Tor1 and vector momentum. Project to height zero in the
identity. The [same argument](../minimal_tower/edge641/PARENT.md)
holds on the indexed dual for the transpose of Y. At the vertex all
charges anticommute. No splitting as charge modules is being assumed.

For each line in C, X from its V must hit at least two of G2,G3,G4.
Otherwise wedging the two missing relations kills its entire two-word
image ([three full row-space tests](../minimal_tower/edge641/two_words.log)).
The first image then consists of cycles. G0+G1 is too small since X(q)
is injective on V. On a single copy of any larger G_r, H(q) has rank
at most 16, **independent of b**: the map V tensor G_r to V has
multiplicity one, so all output copies are proportional. This contradicts
X(q)H(q)=I on those cycles. The indexed dual obeys the same line test.

Consequently the three large-grade multiplicity maps have pairwise
disjoint kernels on each side. Each side needs sum of ranks at least 3b/2.
The two first images annihilate each other since YX vanishes on W11.
There are only 3b large-grade slots. Equality forces b=2d and each
rank d, by equality in the three pair inequalities. On the X side the
three kernels are pairwise complementary d-planes. Use the first two
as coordinates; the third is a graph of an isomorphism. Thus C=D tensor
k² with dim D=d, and the kernels are D tensored with the three lines
(0,1), (1,0), (1,-1), respectively.

### Why mixing different copies cannot evade the bound

Let L_i denote the image of i lowering letters from W11. The universal
exterior-word space modulo **only** these three first-letter relations
is D tensored with the same two-copy model: exterior multiplication
acts on the letter slots, not on D. All further relations only decrease
the image. In particular on any nonzero line in D we can use the
[two-copy swap calculation](../minimal_tower/edge641/PARENT.md).
For T_j the gamma-traceless j-form spinor, V tensor G_r contains T_j
once for each 0 ≤ j ≤ r. At length two, antisymmetry leaves at most
one copy each of T0,T1,T2 (16,128,432) per pair, nothing else. Indeed
for each of j=0,1,2 the three high-grade coordinates are pairwise
independent on the negative swap plane. Their values in the two-copy
dual must lie in three distinct lines, leaving one parameter. For
j=3 the two coordinates are proportional and their lines disjoint.
T4 has no negative swap part. See [first](../minimal_tower/edge641/flip.log)
and [second frame](../minimal_tower/edge641/flip_check.log). At length
three there are at most 231 dimensions per pair by the
[literal](../minimal_tower/edge641/literal.log) and
[block](../minimal_tower/edge641/blocks.log) bounds.

Fix any nonzero line in D and take its pair. The first image contains
one each of G2,G3,G4, dimension 246. On their sum the X(q)-kernel
injects under H(q) into dimension at most 3 times 16 by the same
multiplicity-one argument. Thus the pair's second image has dimension
at least 198, forcing T2 since 16+128=144.

It also needs T1. Otherwise the two-letter action through G1 on this
pair factors through Clifford multiplication, because V tensor G1
is T0+T1. The [additional relations](../minimal_tower/edge641/no128.log)
then kill all three-letter words of this pair. Its entire T2 would be
cycles. But H(q) on one T2 lands in at most one copy of each of
G2,G3,G4 and nowhere else, by the same tensor rule. This gives rank
at most 246, less than 432.

Since **every** line in D hits T1 and T2, both induced multiplicity
maps from D are injective: a nonzero kernel vector would give a line
missing that type. Hence dim L2 ≥ 560d, whereas dim L3 ≤ 231d.
At least 329d dimensions in L2 are X(q)-cycles. Their lifts under H(q)
are killed by every Y: for a cycle z, X(q)Y(v)H(q)z = -Y(v)z = 0
and X(q) is injective at height 11. Yet the common kernel of Y in W10
has dimension at most (512-246)d=266d by the opposite first image.
Contradiction for every d>0.

In fact arbitrary additional G0,G1 slots at height 10 do not help.
Inside that joint kernel there are still only 246d high-grade dimensions.
Even if low slots are unlimited, H(q) from L2 uses at most d singlets
(from T0) and 2d vectors (from T0,T1), by the tensor rule. The total
capacity is at most 265d. This version needs no assumption on low slots.

## Relation to the scalar selectors

For the different [120 scalar quotient](TOP120.md), continuity uses
local freeness on the **whole punctured transverse nine-space**,
not just on the null quadric. The contraction weights {2,0,-2} miss
both {6,4} and {-6,-4}, independently of identification with the dual.
Thus pd at the origin is at least 8, versus exactly 3 for the ordinary
metric tower used here. In a free presentation the first kernel has
pd at least 7. Retaining a nonzero-null wave does not repair this
mismatch. Neither the matched-image defect 329273 nor the 256 waves
count the ordinary 583 at zero.
