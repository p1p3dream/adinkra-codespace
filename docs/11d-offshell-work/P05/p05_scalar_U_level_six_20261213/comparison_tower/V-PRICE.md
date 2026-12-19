# Height 13 prices for the two remaining upper profiles

Continue [UPPER-WINDOW](UPPER-WINDOW.md), for a strict free
deletion of at most 65536 generic Clifford copies. A highest
layer m>=15 now leaves only these necessary possibilities:

* m=15, one S at 15, at least 46981 generic copies.
* m=16, one scalar with exactly 2S at 15, at least 47641 copies.

Not an assertion that either exists. Use the indexed transpose,
not a pairing of physical solutions. The lower tops m=13,14
are not being priced in this note.

## A spinor-spare version of the off-Levi test

For m=16 put W1=(1+c)S, c=x77, s=c-1. The extra S is
the height-15 contribution of key 104. Write L,R for the first images
of the scalar on the two sides, P,P' for their second images.
By [DESCENT](../compensator/DESCENT.md) P and P' have grades
2,3 once each. Consider the perfectly paired spare multiplicities
of Ann(R)/L and Q=Ann(L)/R, dimension s. Let Kj and Uj=Ann Kj
be the forward kernel and transpose image for grade j on the
spare, i.e. the forward map takes values modulo P.

All of Ann(L) pulls back injectively through length 12 only,
by [SEVEN-D1](SEVEN-D1.md). Its copy R is the 3111 line in
occupied test D4: the scalar reading has only head 3111,
and D4 holds since P' has no grade 4. In the [exact lifts](ten_levi_lift.log),
R satisfies F0,F2,F3,F4 and D0,D1,D4.

For j=0,2,3,4 the prequotient transpose image on covectors phi
at 14 killing P lies in Ann(L) and satisfies Fj. Indeed X^t phi
annihilates L, and its projection to Q is the reduced transpose.
Apply [SEVEN-LEVI](SEVEN-LEVI.md) at length 13 on phi. A raising
root from 14 to 16 transforms as just the transverse vector, so
it cannot take Gj to a scalar for these four j. A negative letter
in the word on phi reads X^t phi, with no further negative letter
possible. In the all-positive part the same transverse -5 source
is absent from the head. The resulting one-slot equation is
therefore precisely Fj on that spinor functional. This argument
deliberately omits F1. Since R itself satisfies each imposed
equation, Uj lies in the corresponding solution space modulo R.

The F4 space has only two basis vectors, both at 3111. Their
exact test lists are {0,4,5}, {0,1,4,5}, with F indexed 0..4
and D indexed 5..9. R is in the span and satisfies F2 and F3,
but the first basis vector fails both. Hence F4 modulo R has
dimension one and meets neither F2 nor F3 modulo R. The F023
space modulo R has dimension one too, entirely at 3333.

On the reduced maps DESCENT gives U0 inside U2 intersect U3,
U0+U4=Q and K2 intersect K3 zero. Thus s<=2. If U4 is nonzero
then for s=1 both U2,U3 vanish, and for s=2 both equal the U0
line. Both violate the last kernel test. Thus U4=0, Q=U0 and
s<=1. If s=1 the spare profile is 023 with optional 1, and
0234 on the dual: the extra 3333 line passes D1 and fails
D0,D2,D3,D4. Subtracting R cannot change that head component.
This is exactly the profile of the single spinor top of
[RHO15](RHO15.md), with an extra 3111 component allowed there.

## Measuring the pure paths

For i=1,2,3 let Fi hereafter denote the multiplicity of Vi in
S times the **whole** height-14 layer, not a slot equation.
Write vi for its actual multiplicity at 13. We always charge
all feeders of Vi. By minuscule tensoring and duality the list
is precisely the dominant weights Vi + (±1,±1,±1,±1), once each.
All these loop blocks are nonzero by [PF-LOOP](PF-LOOP.md)
since Vi has positive last coordinate.

For a spinor top the forward second image uses V1 and V2.
In [BRIDGE](../minimal_tower/edge641/BRIDGE.md), grade-2 output,
allow also grade 1. For fixed pair I the skew columns in order
(grade,intersection) are (0,0),(1,0),(2,1),(3,1). The symmetric
probes give a rank-four system with unique coefficients
(1,0,1/4,1/4): [all distinct rows](ten_v_prices.log) count
commutation signs on the identity, single axes and four-blades.
So optional grade 1 changes nothing. On S times grade 2 the full
product term factors through S; the other part is I+B/4, where
B keeps exactly the intersection-one product blocks. The
[576-column check](../minimal_tower/edge641/norm_check.log)
gives eigenvalues 14,5,-2 in order V0,V1,V2. The last two
composite scales are 9/4 and 1/2. They factor through the actual
second image. On a scalar spare we need only V2, as in the
two-21 injection in [RHO15](RHO15.md), or by the same 1/2
return modulo the original images: H(S)P lies in L and H(S)X(S)P
has grade-2 projection in P by DESCENT. Here Alt4 of the Spin(9)
letter S is 2222 + 4000 + 4200 + 4222 + 4400, with neither G2
nor a scalar. See [Weyl extraction](ten_alt4_price.rs) and the
[dimension and Alt2 positive control](ten_alt4_price.log).
Thus the projected return to a new G2 slot kills the old third
image. On the spare the top square holds modulo L, the eliminated
P terms return into L, and X(S)L=P. This gives the same projected
skew equations and the same nonzero V2 gain modulo X(S)P.

On the dual use the nonzero 3333 projection, which cannot be
changed by any old scalar descendants coming from R. It needs
two V2 and one V3 by the graph determinant and mask 65257 in
RHO15 and FREE-33506. It also needs V1. At weight 3333 there
are 11 columns in Alt12 S times S. Occupied G1 has rank 10.
Extract two occupied letters a,b with remaining mask 32232
and contract with the V1 probe: take vector e4 and spin mask 0
(gamma4 kills it), form the sum over j of the two-blade
[e4,e_j] on the pair times gamma(e^j) on mask 0 against the
final spinor. This is equivariant from the gamma-traceless
vector-spinor, so tests only V1. It raises rank to 11. See
[commutator](ten_3333_pair.rs), [output](ten_3333_pair.log),
[reversed Clifford construction](ten_3333_control.rs) and
[output](ten_3333_control.log). The second calculation uses
twice the product minus twice the metric, the opposite pair
order, opposite deletion count and 65521 instead of 1009.
Only the V1 read is needed here.

On a scalar top the original third images use V1 and V2 on
each side when W1 consists only of S. The V2 proof is in
[SEVEN-THIRD](SEVEN-THIRD.md). For V1 write a_j for the
alternating pure words and H for the normalized derivative.
H(u)a2 equals a1 after interior product by u: subtract this
formula, use the square at equal labels, and the difference
factors through Alt3 S, which has no S. Likewise the grade-2
part of H(u)a3 is that of a2 after interior product, since
Alt4 S has no G2. On the V1 summand of Alt3 S this latter map
is nonzero: the two inner paths are through G2 and G3, and
a pure G3 path cannot be alternating because its swap into
G2 is nonzero (entry 63 of [the Gram](ten_flip77_z.log)).
This reasoning would not work with a spare Z in W1.

## Simultaneous prices, separately in each isotype

Use the perfect spare pairs and corrected lifts of RHO15.
After quotienting out the indicated old images, lift kernel
elements by subtracting tensors on the old inputs so that
the contraction vanishes literally. Mixed first derivatives
then pair the lifted kernels to zero by the block diagonal
loop. Thus total rank gain on the two sides is at least the
number of spare feeders. This is a single pairing on all
feeder copies, not a sum assuming independent images. All
enlarged pure images annihilate each other, and the mixed
product factors through the forward quotient of the opposite
annihilator. At the third layer these statements use exactly
M,N,E,E',A,B of SEVEN-THIRD and the lift argument of RHO15.
There is no assumption of a split module. Distinct Vi use
different capacities.

In each row below subtract the used feeder count from Fi, then
add the mixed rank and both pure lower bounds. Write e=0 or 1
for the optional forward vector.

    top                i   used    mixed    pure sum   vi-Fi >=
    spinor             1    5+e     2+e        2         -1
                       2    5       2          3          0
                       3    3       1          1         -1
    scalar c=1         1    8       4          2         -2
    scalar c=1 or 2    2    7+5s    4+2s       2+3s      -1
                       3    4+3s    2+s        s         -2-s

For a spinor the relevant form paths are grades i through 4.
The mixed ranks use the swap from 0234 to 023 with possible
1, restricted to these paths. For V1 rows 2,3 against 2,3
give -4704, rows 1,2,3 against 2,3,4 give -329280. For V2,V3
the dual includes all paths, so the ranks are the numbers of
retained forward paths. For a scalar first subtract one mixed
copy in each form grade and two pure copies each in 2 and 3.
The first spare uses the spinor counts again. Each of the two
mixed borders has one path per available G2,G3 in S times P;
the interior adds the spinor swap, by the block triangular
minor of SEVEN-THIRD. This proves the table without needing
any V1 estimate on the c=2 scalar.

## Column prices

[Enumeration](ten_spare_layer13.log) and [audit](ten_v_prices.rs)
use actual v1 (add the one-step rotation descendant of the height
15 spinors) and actual F1 (include the vector descent from the
height 16 scalar). No such correction enters i=2,3. All keys
through 77 except n=5 and 77 itself contribute zero to the
three differences. Keys 77 and 104 each contribute (-1,-1,-1).

Thus the n=5 columns must supply at least (0,1,0) on the spinor
or c=1 scalar, or at least (2,0) in the last two coordinates
on the c=2 scalar. Prices (7392,24992,7040) and (0,17600,7040)
respectively never exceed package dimensions, including negative
coefficients, on every key 27 through 41. Hence these columns
alone cost at least 24992 or 35200 respectively. The height-14
grade-2 and grade-3 counts both need 2 for the spinor, 3 for
the single scalar pair and 5 for the scalar with one spare.
[Separate price loop](ten_vector_ledger.log) over all contributing
n=6 keys adds floors 21989,22649,44638 including their parent
keys. The sums are 46981,47641,79838. The last is above the
window. The first two are not attainment claims.

