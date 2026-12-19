# A single monomial closes the remaining low-output family

This supersedes the open group-1 subcase of [COVERAGE](COVERAGE.md).
Under the [strict homogeneous weight-two premises](ORDER2.md),
no nonempty combination of the first two groups of COVERAGE gives
a free image. The new step covers the 3520 with **arbitrary**
1408 and 10240 subspaces, with or without 24960.

## An exact kernel element, by height alone

Use the common raw cubic cover, and sum all five doubled weights.
Let H be the ascending exterior product of all masks with at least
three bits occupied. Its weight is (6,6,6,6,6), of sum 30, the
maximum of exterior theta. At parity-axis momentum take

    v = (31,31,31) times theta mask fee8e882
      = x³ times theta_1 H.

Here 1 is the singleton in **mode zero**. The theta degree is 17
and the full weight is (10,8,8,8,8), of sum **42**. Parity momentum
has weight zero. The largest coefficient sums of 1408, 3520 and
10240 are 9,11,11. Thus no output has sum 42. The 24960 operator
can be written through 1144, where the intermediate sum is at most
8+30. This proves a simultaneous integral kernel identity, not just
one equation at zero. It uses no particular slope in either pencil.

By [the ray criterion](TOP17160.md) a free joint image would lift
this vector to an actual kernel section with this constant term.
Take a 3520 row and differentiate in the direction n of
[DUAL10240](DUAL10240.md), the annihilator in mode zero.
Only the following correction could contribute in theta degree 17:

    F(0) u19 = - F'(n) v,     doubled weight (8,8,8,8,8).

Indeed F(0) contracts twice, whereas one variation contracts once
and wedges once. A letter i varies only if even, by wedge at 30-i
with coefficient minus (-1) to the popcount of (i AND 21).
The weight change is (-2,0,0,0,0). There is no differentiation of
an assumed section off the chosen ray; this is the necessary
derivative of the hypothetical lift over the entire local ring.

## Ten reads, no possible correction

Take the highest 3520 functional from [the bank](function3520.tsv)
at output theta H times the letter for the pair {3,4}, mask 24.
For each pair r<s, permute the five mode axes by sending the
ordered list 0,1,2,3,4 to the increasing complementary triple
followed by r,s. Permute every spinor slot by its exterior action,
including its internal sign; reorder theta with its exterior sign.
Weight the resulting row by the sign of this permutation and sum.
This is a legitimate output functional: these transformations on
the five creation modes are in GL(5), whose action on the spinor
differs from its Spin lift by a common scalar; on each fixed tensor
degree that scalar only rescales a functional. Equivalently use the
simple-root words and signs in the first log below.

The pullback through F(0) is identically zero on the **whole** raw
source. Through F'(n) the sum is

    0 + 0 + 0 + 0 + 6(336) = 2016.

Hence no lift exists, even if the other outputs could use separate
corrections. This works whenever 3520 occurs in group 1 since it has
multiplicity one. It does not assert that the other groups vanish
on this vector.

* [Forward computation](high3520.rs), [log](high3520.log).
  The degree-19 exterior maximum is 27, so the cubic needs grade at
  least 13. Enumerating the ordered masks leaves 115 raw inputs.
  The top ten rows have rank nine on the corrections and a signed
  relation reading 2016 on the derivative. The root words are
  zero-indexed from the highest functional.
* [Independent transpose](dual3520.rs), [log](dual3520.log).
  Uses only the highest row, no pivoting, no restriction to
  enumerated inputs. Pulling the letters back in reverse operator
  order gives an empty correction dictionary. Dropping the identity
  leaves 12 entries. Varying the right and left letters gives
  2520 and -504 respectively, so a sign flip or dropped variation
  would change the read.

## Consequence for the quartic intermediates

In particular all weight-two maps representable **without the Cartan
28314 intermediate** fail. Indeed the minuscule inventory leaves
only the first two groups for that route: 274560 and 302016 require
28314. For 4224 and 36960 any map through 17160 kills the end cube
on the grade-18 section, so the nonzero first coordinates of the
[bridge reads](bridge18.log) force x=0 for both pencils. No converse
about the row parameter is needed. The other outputs are in those
two groups already. With a detected output use COVERAGE; otherwise
use this witness if 3520 is present, or [MIXEDPAIR](MIXEDPAIR.md)
if not.

This is a necessary condition on a prospective *free discarded
image*, not a construction using the Cartan slot. It leaves cases
with that slot, higher operators, and general strict irreducibility
modulo gauge open. The ordinary origin 583, matched defect 329273
and 256 nonzero-null states are unchanged. No kinetic or action claim.

Compile the two Rust controls with edition 2021, -O and overflow checks on.
