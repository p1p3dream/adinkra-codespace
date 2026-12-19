# Pure scalar and spinor heads: thirteen further cuts

Continue [SEVEN-LEVI](SEVEN-LEVI.md) with unchanged hypotheses.
There are **35 pending seven-package supports**, down from 48.
The pullback uses generation, not an assumption of a grading.
As before, a functional on the first layer has prescribed one-minus
part at length m-2, and only length m-3 reads the top. On the
all-positive part the off-Levi action cannot reach the head
coefficient at transverse -3 by the chosen raise: it would require
-5 on a head with coordinate bound 3.

## Pure scalar top, m=14

The forward S arrow is injective on multiplicities by the
differentiated square. The slot test therefore requires wedge
by every gamma_+ q to kill f in Alt^11 S at weight 3111 or 3333.
These q images span all eight masks with the first bit set.
Every monomial has (11+3)/2=7 such masks. Wedging by a missing
one preserves its coefficient up to sign, with no collision.
Both head readings vanish, impossible. Five lists start with 42.

## Pure spinor top, m=13 or 15

Let T be the top multiplicity space. Write F_j for the following
condition on a line in T*: the off-Levi slot test from SEVEN-LEVI
has zero projection on grade j in S tensor S. It holds on the
image of the transpose of the forward grade-j map X_j.
Write D_j for the vanishing of the grade-j projection on one
occupied letter paired with the final spinor, for both head
types. This is necessary AND sufficient for the line to miss
grade j on indexed dual descent R. Indeed the descended functional
is tested on every word on the head by placing the extra letter
first on the indexed top. Only length m-3 can read that top,
so its contraction at m-4 tests all words. Testing a highest
vector suffices by transverse equivariance.

In [the slot computation](ten_levi_spin.rs), dir 0 is F and
dir 1 is D. Highest columns are ALL (exterior mask, spin mask)
pairs of the given total weight. Impose all four simple raises.
The gamma sandwich on S tensor S has eigenvalues 9,-7,5,-3,1
by commuting across a j-blade. Project by the product of the
other four factors. At k=m-3=10 each of F2,F3 individually
gives zero across both types. [Direct blades](ten_levi_blade.rs)
instead apply the Clifford monomials to the spinor index and
wedge with its gamma_+ image; a paired creation and annihilation
means their commutator up to scale. The stacked ranks are
[615 and 62](ten_levi_blade.log), full even modulo 65521, for
each grade. Thus X2=X3=0. This contradicts
[THREE-KERNELS](../compensator/THREE-KERNELS.md): grade zero
requires both, and 1,4 alone cannot return. Seven lists start
with 27.

At k=12 use [integer lifts](ten_levi_lift.rs), [output](ten_levi_lift.log).
Indices 0..4 denote F, 5..9 denote D. The modular ranks give
upper bounds on nullities; the listed free-column vectors
back-substitute over the integers, with nonzero independent
free coordinates. Checks for additional vanishing rows are
also exact, not coincidences of modular ranks.

* D4 has one possible highest vector at 3111, none at 3333.
  That vector satisfies D0. A line missing 4 has to use 0 by
  THREE-KERNELS on the indexed dual. Hence R4 is full.
* For the eight pure supports starting 77,45,44 the grade-4
  capacity is t=dim T, so X4 vanishes by the zero product.
  Thus X0,X2,X3 are all full by THREE-KERNELS. Every functional
  satisfies F023. On 3111 the one possible vector satisfies
  D4,D0,D1. On 3333 the one possible vector satisfies D1 but
  does NOT satisfy D4 or D0. Since R4 is full, projection to
  this last line is injective. Hence t=1, 4224 is necessary,
  R0 is full and R1 is zero. R2 is full by SPIN-HOLES.
* Thus u0,u2 are at least 2t. The columns give u0+u1=2t+x42
  and u1+u2=2t+x43. At least one of 42,43 is absent, forcing
  u1=0. This is **not** a contradiction. There is no grade-1
  loop, and X1 is not required to be full.
* On 77,45,44,43,15,14,9 the 32 rank rays give x9<=x77=1.
  Positivity forces equality. On all five equality generators
  x45+x15<2x77, impossible for positive integers. This removes
  just that support. A preliminary stronger claim about x43
  on this face failed and is not used.

[Column and face check](ten_levi_cases.rs), [remaining lists](ten_levi_cases.log).
The pending lists are not positive constructions. In particular
the [conditional integer screen](ten_levi_fibre.log) on the
eight prefixes plus three height-16 scalar tops is not a
sufficiency test. The latter have t<=1 since Alt^13 S is dual
to Alt^3 S=3111+3311, so only 3111 can pair with a head.
No result about a kinetic action follows.
