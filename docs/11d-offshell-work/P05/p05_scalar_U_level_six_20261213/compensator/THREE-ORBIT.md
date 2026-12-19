# Three massive types: a finite screen at arbitrary multiplicity

Under the same [ordinary metric hypotheses](TWO-ORBIT.md), a solution
with exactly three outer orbits has generic right multiplicity at least
**1728**, hence at least **113,246,208** component fields in total after
gauge, before equations. Equivalently, below this threshold it takes at
least four types. This is not a uniform improvement of the earlier
[770 bound](../minimal_tower/edge641/END770.md) for arbitrary support.

Two clarifications on the two-type argument: the rank plus opposite
rank bound b applies separately to each large grade before summing.
Extra relations can mix the D lines: each T1 and T2 multiplicity map
is still linear on D by the universal multiplicity-one result.
The [short proof](THREE-KERNELS.md) bypasses the two-word argument entirely.

## Finite reduction

Fix one of the 15 anchors x supplied by the singlet argument. Order the
two other labels y,z lexicographically, n=z₁ in doubled coordinates.
For n≤9 keep all labels. If n≥10 then x₁≤8<n-1.

* If y₁<n-1, only z reaches the top and N has no height n-1.
  The [single-tail rule](../first_slice/README.md) makes the top of W
  copies of either the singlet or the spinor V of Spin(9). In the
  singlet case W one step down has exactly one V per singlet. Each side
  needs that many V by injectivity at fixed unit label and equivariance;
  their images must annihilate each other. In the spinor case there are
  only three large-grade slots per V, contradicting the four-slot bound.
  Thus y₁≥n-1.
* In every anchor there is a [negative lift coefficient](simple_parent.log)
  of height ≤7, outside the correction rows. A label with first coordinate
  h only contributes at heights ≥h-10: in the alternant its shifted
  first coordinate has magnitude h+8, loses at most 8+1 to the simple
  and the short-root shift and then 9 to rho. Thus n≥19 is impossible.
* If both labels have height n, the top B4 character has at most two
  D4 tails up to last sign. A B4 summand with doubled first coordinate
  k contributes at least 1+floor(k/2) distinct absolute tails by the
  interlacing intervals (multiply the four interval sizes). Therefore
  k≤3. If only z has height n, the top is singlet or V, and its product
  with V contributes D4 tails of first coordinate ≤2 at the next height.
  Only the tail of y can contribute a coordinate >2 there. A B4 summand
  with first coordinate ≥5 would supply at least two such tails: either
  another coordinate can vary with the first fixed, or the first can
  decrease by two. Thus ≤4 suffices in all cases.

The independent screen allows tails through 5 above n=9, covering even
the possible extra case 4. The primary screen uses 3. In fact a lone
tail starting at 4 must be (4,0,0,0), since variation of any other
coordinate would supply a second tail starting at 4. It requires a spinor
top and adds only Sym²₀(9) minus 9 by interlacing, hence no large-grade
slot. This refinement is not needed for the independent count.

## Two exact tests

The lift must be nonnegative outside 55 and strictly positive on
65,165,320. We drop the 55 constraint only for the initial screen.
Multiplicities must be strictly positive, with no imposed upper bound.

* [First implementation](three.rs): short-root fold, then all extreme
  rays of a pointed three-variable cone by pairwise cross products.
  Strict rows must each be positive somewhere on the closed cone;
  summing the witnesses gives simultaneous positivity. Of 480225
  anchored triples, 78 clear the negative-row test. After eliminating
  ratios and removing duplicates, [14 supports](three.log) remain.
* [Second implementation](three_check.rs): opposite half-spin convention,
  shifted D5 multiplication and subtraction of complete branching rows.
  Normalize one coefficient to one and eliminate the other two by
  Fourier-Motzkin with strict flags. With the wider tail allowance and
  anchors deduplicated first, [501755 unordered triples](three_check.log)
  yield the same 14 supports. This compares supports, not proposed
  realizations or integer solutions at a particular mass.

## Six eliminations

Numbers refer to consecutive lines of [three.log](three.log).
Lines 1,3,5,13,14 have top copies of V. At one step below, the extra
contribution from N is absent except at line 3 where it is copies of
the transverse eight, lifting to 9 minus 1. Therefore the same 4c
versus 3c contradiction applies.

Line 7 has multiplicities (u,v,w) of the 120,45,paired 144.
The lift at 55 is -w so w=1. The rays force v=u+1. Equivalently
the mandatory 65 gives v≤u+1, and nonnegativity of the singlet in
W10 gives 1+u-v≥0; the opposite inequality follows from the
cone rays. At height 10 we have the five grade capacities

    (1+u-v, 1-u+v, 1+u, 1, 1) = (0,2,1+u,1,1),

using 28 = 36-9+1 and 8 = 9-1 on the transverse torus.
Each side lacks a singlet, so both must use grade 4 by the
[first-jet lemma](THREE-KERNELS.md). There is only one slot.

## Costs and open cases

[Dimensions and marked rows](three_mass.log) come from
[direct D5 products](three_mass.rs). Among the eight remaining supports
2,4,6,8,9,10,11,12 all but line 4 already cost at least 6624 from
one copy each. Line 4 has multiplicities (a,b,c) of the paired
16,144,560. The mandatory 65 has multiplicity -a+2b-2c≥1, so b≥2
and the price is at least 32+2·288+1120=1728. At equality (1,2,1)
passes the character check. Its top at height 11 is 16+128:
the paired 560 contributes the two 56s of Spin(8), lifting to
128-16. At height 10 there is exactly V tensor (16+128).
Applying the spinor-only count without this extra 128 would be invalid.
The first open problem is to test the two coupled top types.

This is not a test of a particular action or a result about a different
gauge tower. No strict realization at 1728 has been obtained.
