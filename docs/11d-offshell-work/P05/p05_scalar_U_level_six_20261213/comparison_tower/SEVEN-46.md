# A two-ended obstruction on the four-form top

Continue [SEVEN-FOUR](SEVEN-FOUR.md) with its origin and strict
free-deletion hypotheses. This removes 11 pure and three mixed lists
from 85, leaving **71 seven-package supports**. No physical test is
used. Indexed dual means transposed raising, not a Ward pairing.

At first height m=14 let the top be a G3 + b G4, b>0. Here G_j is the
j-form on the transverse nine-space. Write V_h for the gamma-traceless
spinor h-form, h=0,...,4. Thus S x G_j contains V_0 through V_j once.
Assume that one height down the multiplicities u_i of V_i satisfy

    u0 + u1 = 2(a+b),    u3 = a+b,    u4 = b.

There is no condition on u2. We prove this impossible.

## Dual lines on G4 must use at least one of V0,V1

A missing pair on any marked G4 line gives first-letter relations
V0+V1. With e_i the exterior basis and e^i its metric dual, take

    sum_(a<b<c) gamma(e^a wedge e^b wedge e^c) s tensor e_iabc,

for every i,s. These are the image of V x S. To see the image
precisely, in an orthonormal frame rephase each spinor component
at a four-subset I by gamma_I inverse. The shuffle sign cancels:
gamma_I is the same shuffle sign times gamma_i gamma_(I-i).
This gives ordinary subset incidence on the rephased components.
More generally the h-subset version maps onto the initial segment
V0 through Vh: incidence is injective up to level four by the Boolean
up/down commutator (DU-UD=(9-2h)I). Orthogonal differences of
these nested images are the individual V_h. All this is unchanged
by switching to the split basis in [SEVEN-FOUR](SEVEN-FOUR.md).

At length k wedge the relations by all k-1 other letters. Using
[these rows](ten_four_low.rs) the [dominant ranks](ten_four_low.log)
over 65521 are 9824/9973 at length 11 and 1466/1466 at length 13.
The two stages together used 193364640 eliminator visits within
the 200000000 cap. Triples are antisymmetrized, with dual metric
factors 2 on the eight null axes and 1 on the parity axis. The
upper counts are bounds over characteristic zero, not exact kernel
claims from modular rank deficiencies.

At 11 the [orbit sum](ten_four_cartan.log) of the upper multiplicities
is 9504. This is attained. Take e0123 and wedge the eleven different
spin letters with at least two occupied bits. The coefficient of this
monomial kills **every** multiple of every first relation: to read
e0123 the complementary three operators are annihilators, leaving
at most one occupied bit in the contributed letter, regardless of
the ten other letters. The monomial is highest: the space of these
eleven letters is preserved by simple raises (move a bit or add one)
and e0123 is highest. Seven of the eleven masks contain each bit.
Thus the weight is 3333+2222=5555. This proves survival of a highest
vector, not just a weight. Its Weyl dimension is 9504.
[Independent Freudenthal recursion](ten_equal_cert.rs) matches all
15 reported upper multiplicities, including 43,28,19,13,10 at
1111,3111,3311,3331,3333. These are weights of the one constituent,
not separate highest types.

The opposite generators kill the top and move first. A last nonzero
word on this indexed dual line would pair with the head
[Gamma_3 or a quotient](TEN-GATE.md). Its heights are odd, at most
3 in absolute value. Length 13 vanishes, 12 has even height, and
at length 11 the only possible target types at height 3 are 3111,
3333, neither 5555. This excludes the missing pair.

## Dual lines on G4 must also use at least one of V3,V4

Let P_h denote the orthogonal projection to V_h. In the rephased
frame they are the spectral projections of Johnson adjacency on
four-subsets, eigenvalues (4-h)(5-h)-h by the same up/down identity.
Their rows at distances r=0,...,4 are

    (1,1,1,1,1)/126
    (20,11,2,-7,-16)/315
    (15,3,-2,0,9)/70
    (40,-2,-2,5,-16)/105
    (10,-2,1,-1,2)/30.

Before rephasing each entry multiplies a Clifford product on 2r
axes, up to a sign. Partial transpose in S therefore multiplies
the displayed entries by (-1)^r. For P=P3+P4 the eigenvalues of
that transpose on V0,...,V4 are (1440,1440,432,432,270)/630.
See the individual [Johnson rows](ten_blade_gram.log) and the
independent [Clifford conjugation calculation](ten_hodge_exact.log):
transpose is I+(B-9)(B+7)(B-1)^2/384 on the blade eigenvalues in
[SIX-GRID](SIX-GRID.md). The trial 10P3+7P4 at the end of the
Johnson log **failed** its strict gap assertion. It is not used.

A length-11 functional if both channels are absent is killed by P
on any one occupied slot with the top. Sum over slots and pass to
five complementary holes as in [SPIN-HOLES](SPIN-HOLES.md). The
partial trace is (768+672)/126=80/7 times identity. Five times
the maximal transpose eigenvalue is also 80/7. Equality requires
every hole-top pair to lie in V0+V1, since each individual spectral
deficit is positive semidefinite.

But on such a tensor the total quadratic Casimir has expectation
at most

    max c(Alt^5 S) + c(G4) + 5 (18 - c(S) - c(G4))
    = 36 + 20 + 5 (18 - 9 - 20) = 1.

This is the sum of the exterior and top Casimirs and the five
cross terms, with pair Casimirs at most c(V1)=18. In doubled units
c(w)=w.(w+(14,10,6,2))/4. The maximum on the exterior power follows
by counting the distinct masks [here](ten_equal_cert.log); 5311
attains the bound. Every total type is spinorial, with Casimir at
least 9. Hence length 11 vanishes. The same head argument finishes.

## Why the endpoints split even in the mixed case

Write K_i,D_i for forward and indexed-dual multiplicity kernels and
L_i for the transverse loop pairing. All loops are nonzero on each
feeder, as are the consecutive edges through the same feeder
([loops](PF-LOOP.md), [edges](ADJACENT-BLOCKS.md)). Each block is
a scalar times the ordinary multiplicity pairing. By the mixed
first derivative and zero product the capacities are at least the
input multiplicities; at equality K_i,D_i are exact annihilators
for L_i. Thus 0,1 are separately tight, as are 3,4.

At the high pair only G4 feeds V4. The edge gives projection of K3
onto the G4 part inside K4. Conversely insert K4 into that summand:
it kills D3 by the edge, hence by the loop on this one species, so
it lies in K3. Likewise for D. Therefore D4=0 by the high-pair
result, and K3,K4 contain the full pure G4 part.

At 0,1 both species feed both endpoints. The two edge inclusions
E K0 inside L1 K1 and E' K1 inside L0 K0 are equalities by
invertibility and dimension. Thus K0 is stable under the diagonal
round trip, and the same holds on the dual. The two eigenvalues
are distinct even in absolute value. Indeed in isometric frames
the squared block norms b_ij are a fixed positive normalization
per edge times the squared reduced coefficient. Consequently compare
b01^2/(b00 b11) across the two species (a strict difference suffices).
From the row sums and Casimir sums in SIX-GRID, the three entries
b00,b01,b11 scaled by 63/16 are

    G3: 63,504,792;      G4: 7,560,88.

[Arithmetic](ten_equal_cert.log) checks the strict difference.
The kernels therefore split by species and agree within each
species across the pair. The low-pair result now forces D0,D1
to have zero pure G4 part. Both forward kernels contain it all.

This leaves only V2 on each nonzero forward G4 line. But the
same-sign first return compressed back to that line must have
symmetric label part I. With just V2 present it is a scalar times
P2. The distance-two entry -2/70 is symmetric and nonzero, while
the identity has zero there. This contradiction needs no separation
of the V2 kernels.

## Ledger

[Column certificate](ten_corner_46.rs) and [ray verification](ten_46_verify.rs)
agree. In the two prefixes 46,45,29,28 and 46,45,44,29,28 the top
has coefficients d,-d,d,a,b in G0 through G4 respectively, with
d=x46-x45+x44 (absent packages count zero), a=x45-x46 and b=x46.
Positivity forces d=0. At first descent u0+u1=2(a+b)+d and
u3=a+b,u4=b. This excludes 14 supports and leaves **71** in
[the pending ledger](ten_corner_46.log). The independent check
uses the exported layers on the original rank rays. No inference
is made here for an added 30 slot, which changes u3.
