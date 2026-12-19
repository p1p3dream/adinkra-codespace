# Upper spinor-form tests at height 13

Work under [FREE-DELETION](FREE-DELETION.md), in doubled coordinates.
Write S,Z,W,V3,V4 for the transverse spinor and gamma-traceless
spinor forms of ranks 1 through 4. At m=13, for dim X <= 65536,
neither V3 nor V4 can occur. Below 46981, W cannot occur either.

## Profile ledger

By [RIDGE](RIDGE.md), n=5 and the transverse top has first
coordinate at most 3. Tops with only S and Z were excluded
without any price hypothesis by [TORUS13](TORUS13.md). Price the species S,Z,W,V3,V4 by Spin(8)
branching at 1440,8832,24992,39776,32736 respectively. Ignore
additional S throughout. It feeds no channel with first coordinate
4. Use keys 17..26 of [the bank](c1_prices.log); 12..16 affect
none of these channels. At least one key 17..26 is needed. Thus
W+V3 already costs at least 65538, V3+V4 and two V4 cannot fit.

[Generator](ten_upper13.rs), [7217 profiles](ten_upper13.log):
tuple (Z,W,V3,V4), surpluses d at

    4000 4200 4220 4222 4400 4420 4422 4440 4442 4444,

relaxed cost, key counts. For multiplicity p feeding a channel,
capacity is p+d. Impose nonnegative capacity, d>=0 at loops and
d_i+d_j>=0 on edges with identical feeders. These are necessary
by the two crossed orthogonalities of RIDGE. [Audit](ten_check13_high.rs),
[output](ten_check13_high.log) inverts the branching intervals in
reverse order, reconstructs feeders by all sign shifts, prices by
squared Weyl factors and matches the entire set, including costs.
It uses the same character bank. No small support assumption.

Write K for the kernel of X (forward lowering), D for the kernel
of the indexed dual action, U=Ann K. On every adjacent pair the
projection of D on shared species, multiplied on each by a nonzero
scalar, lies in the neighbouring U by [ADJACENT-BLOCKS](ADJACENT-BLOCKS.md).
On the sides together the ranks cost at most capacity. A tight loop
and a connected tight chain with the same feeders propagate the same
pure miss on one side. At a shared tight child with a loop, insert
the pure miss by the nonzero edge and proportionality to its loop
on that species, as in RIDGE.

## The two higher species

* V4, 1587 profiles: 4444,4442,4422 tight. Propagate a pure
  miss from 4444. The remaining extreme output is 4222 only.
  Forward, the [seven-derivative hit](EIGHT-SUPPORT.md) at -3
  needs Spin(7) 333 of dimension 112 against 222 of dimension 35
  at -4. Dually on highest 3333 only the positive-first letter
  (+---) can reach 4222. By strict anticommutation at the vertex
  move any forbidden letter first, up to sign, and repeats vanish.
  Eight negative-first letters plus one give length at most nine;
  the [head pullback](SEVEN-LEVI.md) needs ten.
* **Seven exceptions** include keys 24,25,26 together, minimum
  61050. Do not assume 4444 tight. Instead 4222,4422,4442 are
  tight with V4 alone feeding each. On the common miss the only
  permitted channels are the endpoints 2222 and 4444. In that
  five-node order the [SIX-GRID](SIX-GRID.md) operator B is
  tridiagonal with upper (44/5,15/2,6,4), lower (6/5,5/2,4,6)
  and diagonal (1/5,3/10,1/2,1,3). Indeed dimensions are
  126,924,2772,4158,2772 and Casimirs 20,30,38,44,48 with
  c(V4)=33. Row sums and Casimir moments determine each next
  edge, using weighted symmetry. The endpoint minor of
  (B-9)(B-5)(B+3) is diag(132/5,-24), off-diagonals zero
  by distance four. Verified by the integer audit. A return
  supported there is zero, contradicting its symmetric part I.
* V3, 623 profiles: the four 44** nodes are tight. Propagate
  from 4442 through 4440 and 4422 to 4420 (V3 only). Forward
  the -3 slice 331 needs 112 against 21+35 in 4220,4222.
  Dually a ++ letter applied first to the highest 3331 would
  require first two coordinates 44. Hence no such letter can
  occur in any reading. Dual exterior masks 0,4,8,12 are
  forbidden. At length 10 the four simple raises and gamma
  trace on all remaining highest columns give full ranks 76/76
  and 757/757 at 3111 and 3333, as in [FREE-33506](FREE-33506.md).
  [Test](ten_head3331.log), [opposite pivot order](ten_head3331_control.log):
  dropping the mask restriction leaves modular nullity 12 on
  each head, not a claim about an actual quotient.
* Six V3 exceptions, minimum 63371: just 4420 or just 4440 has
  positive surplus among its six upper channels. All other upper
  nodes are tight, connected to 4442 and V3-only. Thus only
  2220,2222 and that one channel are possible on the miss.
  [Cubic](ten_v3_upper.rs), [rows](ten_v3_upper.log) 000100
  and 010000, first rank 3/3 at 1009, using [the 3331 graph](ten_grid.log).
  Only the three-column ranks are used. Compression onto a
  chosen top line is valid on either side by the first derivative
  of the square; other top species need not split.

## Six high projections for W

Order the channels as 4400,4420,4422,4200,4220,4222 numbered 0..5.
Use F for a necessary equation on a transpose image U and O for
the occupied equation on D; the logs call O by the name D and
number its rows 6..11. Use these tests on **pure** functionals.
By [SEVEN-LEVI](SEVEN-LEVI.md) and [SEVEN-HEADLINES](SEVEN-HEADLINES.md)
the two possible readings are highest tensors of weights 3111
and 3333 in Alt10 S times W (or Z). Impose four simple raises and
gamma contraction on every weight column in S times the exterior
form model of W or Z. For O remove an occupied letter with its
exterior sign and retain the letter in the paired channel. For F
insert the gamma-plus image of its signed complement: for odd
letter mask a insert 16-a with sign (-1)^popcount(a & 10) and
the insertion sign. The all-positive error would require head
coordinate -5, absent. Both use the same equivariant projection.

At two fixed signed extreme axes, the letters and the corresponding
two-form spinor leave a 4 each of Spin(5). Their symmetric part
is 4422, the tracefree skew part 4420, the skew trace 4400.
On compact masks 0..3 the symplectic trace has the same sign on
(0,3) and (1,2), up to a common factor. At one signed extreme
axis i, the slices for W and Z are the 48 and 8 of Spin(7).
For h=1,2,3 use the h-form projections (7,21,35), each of
multiplicity one, giving the last three channels. For W write
the spinor form as e_i wedge sum e_j w_j on this slice. Take

    sum_j e_j wedge B(letter, gamma_opposite(i) gamma_[h-1] w_j).

For Z omit e_j and use h gamma indices. These are Spin(7)
intertwiners; the opposite gamma supplies the pairing on the
slice. Read only unpaired null output axes, with dual axes in
the blade, absorbing common metric factors. Each nonzero read
tests the unique corresponding summand by Schur; a subset of
rows is sufficient. All signed extremes are included.

[First W](ten_wproj.log), [Z](ten_zhigh.log), and
[second construction](ten_walt.rs), [explicit full ranks](ten_walt.log):
reverse columns, move the blade to the other input, use the
global two-axis Clifford contraction and its vector version
instead of the compact skew rows. The W primes are 998244353
and 1000000007. The [integer control](ten_slice_sign.log)
checks gamma adjoints on 2304 entries, all 32 signed slices,
and detects the reversed relative sign on 48 entries.
The decisive stacked tests have **zero** nullity at both heads:

    W: O0+O2, F4+O1, F4+F0, F4+F3, F4+F5, O5 alone.
    Z: O4+F3.

Here + means stacking, not adding. Each second W test is full
on 11 and 15 columns (3333 and 3111), Z on 6 and 13. The
modular highest kernels use independent free coordinates;
a characteristic-zero solution over the rational matrices
would give a primitive integral solution with a nonzero free
coordinate modulo the test prime. No modular deficit is used
as an upper bound on rational rank. No projection through a
modular nuisance space is needed.

## W below 46981

There is just one W. The ledger sets aside 4641 higher-cost
W profiles. Use the following disjoint cases on the rest.

* Four negative: row (8,8,8,0,0) is negative, no key 0..16
  or extra S improves it. Two G4 deficits: the loop at 2222
  needs key 16, which cannot fit. One W+Z G3 deficit: 2220
  has negative surplus, 2222 is tight, and the identical-feeder
  edge needs 15 or 16, neither affordable.
* 252 without Z: 4420 and 4422 tight. D at 4420 is zero by
  the edge to 4220 and F4+O1. D at 4222 is zero by O5.
  Hence X at 4420 is zero, forcing D at 4400 and 4422 zero
  by those two edges. Thus X at 4422 vanishes and at most
  one of 4400,4222 can be used (at least one tight). If X
  uses 4220 it can use **none** of 4400,4200,4222: their F
  conditions stacked with F4 are full, and on a single W
  every nonzero transpose image is the whole multiplicity dual.
  The -4 slice then has at most 21 slots. Without 4220 it has
  at most 7+max(27,35)=42. Both fail the -3 hit of dimension 48.
* Eleven with Z and deficit at 4220: D there is nonzero.
  Here 4400,4420,4422 are all tight.
  A W component forces X at 4420 full by the nonzero 4220-4420
  edge, since only W feeds 4420. The tight W-only chain
  4400,4420,4422 with loop at 4422 then makes D full at
  4400 and 4422, impossible by O0+O2. So take a pure Z
  functional. The 4220-4200 edge puts it in U at 4200,
  impossible by the pure Z test.
* 83 with Z: propagate a pure W miss from tight 4422 to tight
  4420 and 4222, then to 4400 or 4220, whichever is tight.
  Use the shared loop at 4222 and the identical feeders down to
  4220. Both sides are excluded by [the two-positive-letter
  test and slice count](FREE-40000.md).

This uses no information from the spectrum of the discarded object.

