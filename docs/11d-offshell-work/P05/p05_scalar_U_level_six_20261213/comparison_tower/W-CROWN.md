# Height 13: the 3311 top

Use the 7217 profiles and conventions of [HIGH13](HIGH13.md).
Only S=1111, Z=3111 and W=3311 can remain, with some W.
All ranks below are on multiplicities. Write K for a forward
kernel, U=Ann K, D for the indexed-dual kernel. At a channel
with p feeders and u slots put d=u-p. Thus dim U <= dim D+d.
A nonzero adjacent transfer sends D into the neighbouring U
on common species, scaled diagonally by species. At loops use
the same statement with an invertible diagonal. On an edge
with identical feeders, d_i+d_j>=0; at equality both inclusions
are equalities, by summing the dimension bounds. These facts
do not identify the scalars across species.

## The fixed label

On the extreme first-coordinate -3 slice the same X(q), with
q the sum of masks 0 and 14, must inject to -4 by
[EIGHT-SUPPORT](EIGHT-SUPPORT.md). The labels form an eight of
Spin(7); q is nonnull **in this eight** by complement pairing.
This is the seven-derivative argument, not exactness at an
isotropic Spin(9) label. Its stabilizer is the subgroup G2 of
Spin(7) fixing a unit spinor (not the two-form channel). The
map is equivariant for this subgroup. The slice of W is
48=7 times 8 minus 8, hence 7+14+27 since 8 restricts to 1+7.
The slice of Z is 8. The relevant output slices restrict as

    4000       1
    4200       7
    4220      21 = 7+14
    4222      35 = 1+7+27
    4400      27
    4420     105 = 14+27+64.

Indeed take exterior square and cube and traceless symmetric
square of 7; for the hook subtract 35 and 7 from 7 times 21,
using 7 times 14 = 7+27+64. These products follow directly by
the G2 weight rule (the seven weights are zero and six short
roots). No higher slice is being ignored when 4422 is absent:
the list is the spinor product of the stated top species.

Use the slot numbering 0..5 = 4400,4420,4422,4200,4220,4222
for the F and occupied O tests of HIGH13. On Z the pure
O4000+F4200 test of [FREE-58761](FREE-58761.md) forbids D4000
even when 4200 has surplus. Indeed only Z feeds 4000 and the
edge carries that tuple into U4200 with zero W component.
Thus d4000>=0. The [joint axis test](FREE-48675.md) gives
D4200=0, hence also d4200>=0.

When 4420 and 4422 are tight use [FREE-56223](FREE-56223.md):
both are forward absent and D4400,D4220,D4222 vanish. In
particular d4220 must be positive, else no 14 can receive the
one in W. If 4400 and 4222 are both tight the 27 is missing
too. This explains the mixed 'prior' exclusion after the 14
test. Retain the dimension inequality of FREE-58761, including
the two-W version, and the Z-miss argument there. No count
at 4000 exceeds the lesser of its surplus and its Z feeders.

## One W, no Z, arbitrary S

A forward 4220 use would leave no other first-coordinate-four
channel. Indeed F4 stacked with any other F is full: use
[HIGH13](HIGH13.md) and [the remaining pairs](ten_w4220.log),
11/11 and 15/15. On one W a nonzero U there is the full line,
so the tests apply to the same head tensor. But 21 < 48.
Thus 4220 is absent. O4+F3 is also full by the same log and
the edge, forcing d4220>=0. If 4420 and 4422 are tight,
the missing 14 now excludes W even with surplus at 4222.

Suppose instead just 4222 and 4422 are tight (4420 unrestricted).
O5 forces D4222=0 and tightness kills U4222, then the edge kills
D4422 and tightness kills U4422. Thus 4420 is needed for the 14,
4200 for the 7. This removes 4400 by the [three simultaneous
tests](FREE-57147.md). It also removes 2220 **on W**:

* Stack F4420 and F4200 on W with F2220 on W together with a
  free S nuisance tensor. If U2220 sees W, normalize its W
  coefficient to one. All S terms can be collected in this
  one nuisance tensor per head. There is no condition that
  the 2220 image split between W and S.
* [Reader](ten_crown_mix.rs), [slot 7](ten_crown_mix.log):
  13/13 at 3333 and 20/20 at 3111. The W projection wedges
  its two-form with the vector spinor bilinear; the S part
  uses the three-blade. The null-axis shuffle signs are
  exterior signs. These are the unique couplings up to scale;
  only unpaired outputs are required. The two high projections
  use the alternate basis of HIGH13.
* Remaining mask 10001101 = 2200,2222,4200,4420 has first
  rank 4/4 in [the cubic](ten_crown_four.log), so even that
  support cannot reproduce the normalized square. The rank
  of a larger mask would not suffice.

## One W and one Z with s extra S, tight 4420,4422,4222

The W line can use at most 4200,4220,4400 above the low
channels. It needs **at least two** of the latter: in
[the cubic](ten_w88.log) the three upper columns have rank
three, and adding any one of 2200,2220,2222 gives rank four.
Use the first ranks, not the augmented ranks. As in SIX-GRID
the dimension denominators are units modulo 1009. Compress
the first derivative to the W line.

Write u_j for slots at G_j, d_j=u_j-(2+s) for j=2,3,4.
The four additional necessary inequalities are

    d2+d3+d4 >= 1                 d3+2d4 >= 1
    u2+2u1+d4 >= 3                u3 >= 2.

1. The loop gives d4>=0, and both adjacent sums are nonnegative.
   At d4=0, U4222=0 forces D4 pure S. The tight loop makes U4
   pure S too, so D3 is pure S. If d2+d3=0 then U2 is pure S
   by edge equality, leaving W only G3. If d3=0 then U3 is
   pure S by equality with G4, leaving W only G2. Both fail.
   At d4>0 use d2+d3>=0 and d3+d4>=0 directly. This does not
   assume strict inequality on the 3-4 edge with positive d4.
2. G1 has just P=Z plus the s spinors. G2 has P and W. The
   projected D2 annihilates the transfer of K1 on P, so
   dim D2 <= 1 + dim P - dim K1; the extra one is W. Thus
   dual rank at G2 plus forward rank at G1 is at least dim P.
   Reverse the roles to get u1+u2>=2(1+s). Only s=u1=d4=0
   and u2=2 could violate the third inequality. Here D1 gives
   a pure Z line in U2 while the dual rank at G2 is at least
   one too, so U2 is exactly Z. W misses both G2 and G4.
3. Restrict the dual G3 kernel to inputs supported on W+Z.
   It has zero intersection with these inputs. That is enough
   for rank at least two, **not** an assertion that every mixed
   kernel vector has zero W and Z coordinates.

For the last test use the simultaneous occupied and nine
gamma-rotated insertion equations of [FREE-46981](FREE-46981.md)
at length 10. The retained insertion comes from raising a
length-11 relation as in HIGH13. Use all simple-raise and
gamma-trace equations on both species at the two head weights.
In both families project by exactly the same map: for a form
index f of length h=1 or 2 and a spinor pair, wedge f with
their (3-h)-blade. Keep unpaired null output triples only.
The sign for a missing index k includes one minus per index
of f above k; metric mates in the blade contribute a common
power of two per species. Reversing blade order likewise
changes just the species scale. These nonzero maps are
multiplicity one. In particular on a gamma-traceless highest
form-spinor with unpaired positive form axes and spinor mask
15, complete its axes to a positive triple and use the label
with just the added bits set. The contraction with mask 15
after the annihilations is nonzero.

[W+Z](ten_wz_low.rs), [998244353](ten_wz_low.log) gives 17/17
at 3333 and 28/28 at 3111. [Reversed blades](ten_swz_low.rs),
[1000000007](ten_swz_low.log) gives the same ranks without S.
The joint 31/33 including S is not a certificate of full rank.
All full tests include the entire modular highest kernel, so
reduction of a primitive integral solution is excluded. Apply
separately to each head copy, then use joint injectivity of
the head reading. No word-length grading on the fibre is used.
