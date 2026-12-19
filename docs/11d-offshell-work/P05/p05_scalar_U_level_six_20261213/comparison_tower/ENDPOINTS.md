# Two-type classification: 36960 and 4224

Use A,B,C,D and the strict free-image problem of [JOINT-PENCILS](JOINT-PENCILS.md).
The rows are

    x A + (x+y) B,     r C + (s-8r) D.

A and C factor through G and ker A = ker G. The following
additional tests leave **only G together with D** undecided among
nonempty systems supported on these two types. This is an
equivalence of kernel tests, not evidence of existence. It does
not classify maps with additional inequivalent types.

## Endpoint x=0, r nonzero, s-8r nonzero

On each coordinate slice of dimension m from JOINT-PENCILS,
first restrict to ker B. On that restriction use both sets of
pure constraints from [C D], since r and s-8r are nonzero.
They give full column rank on the restriction in **every**
weight. Thus the same seven-type upper support and strictly
negative separator of JOINT-ANCHORS apply, even with additional
outputs. [Reader](slopes36960/src/bin/endpoint.rs),
[even](endpoint-even.log), [odd](endpoint-odd.log),
[checker](check_endpoint.rs), [join](check_endpoint.log).
The reported remaining field is conservative: zero exactly
when pure constraints exhaust the restricted columns; otherwise
it retains the entire initial restricted dimension.

## Endpoint s=8r: C with any 36960 line

Here the 36960 plane kernel lies inside the joint kernel, as
C factors through G. Therefore the two negative terms certified
in [PLANE36960](PLANE36960.md) are retained. For x nonzero,
x+y nonzero and x != 5y, adding C can only improve the positive
bounds of [ALL36960](ALL36960.md), so the same (6,6,6,4,0)
contradiction holds. If x+y=0 the kernel is just ker G.

Two cases need more data. [Integer reader](slopes36960/src/bin/cartanc.rs)
uses the same coordinate slices and restricts first to ker C.

* For x=0, the exact deficiency of B on the restricted slice
  is bmiss. In each weight, m minus bmiss equals the modular
  lower rank used in PLANE36960. This is a lower bound on the
  full joint rank, not proof that B and C recover G.
* For 5:1, only the five residual weights in ALL36960 require
  attention. On three of them the pure constraints of [A B]
  on ker C already give full rank there (remaining zero).
  For the other two, use fresh exact rows 5 row0 + row1,
  and row0 + 8 row1 on 4224, on the **whole** highest space.
  The [reader](slopes36960/src/bin/exception.rs) gives
  [ranks](exception.log) 62 at (5,3,1,1,1) and 48 at
  (6,2,2,0,0). This restores the required positive bounds.
  No inference uses the 55 test after adding C.

[Even](cartanc-0.log) and [odd](cartanc-1.log) inputs are
disjoint. [Check](check_c.rs), [log](check_c.log) reconcile all
166 weights and all five rank requirements. Unlike the first
endpoint this proof needs the lower inclusion, so extra equations
are allowed here only if they too kill the 36960 plane kernel.

## Cases and multiplicities

If one type is absent, use the isolated results [here](PLANE4224.md).
Otherwise choose one line in each of the included multiplicity
spaces. If x+y and s-8r are nonzero and either x or r is nonzero,
apply JOINT-PENCILS or the first endpoint above. This is stable
under adding equations. If both spaces contain a non-Cartan
direction and one is a plane, a choice of this kind is always
possible (choose a mixed line in the plane). The remaining
pair of non-Cartan lines with x=r=0 fails by [COVERAGE](COVERAGE.md)
without unrelated outputs.

If the only 4224 direction is C, use the second endpoint for
a single 36960 line and PLANE36960 for the full 36960 plane.
If the only 36960 direction is A and there is a non-Cartan
4224 direction, one is testing G with D, since C vanishes
on ker G. For this last problem [the preliminary bound](g42.log)
from joint_anchors G42 is one-sided. No rank equality or
freeness verdict is inferred.

Reproduce via the locked release Cargo project slopes36960:
endpoint and cartanc each take a single parity bit; exception
takes no arguments. Use Rust 2021 with overflow checks for both
standalone checkers. No change to the nonzero-null 256, ordinary
origin 583, matched defect 329273 or the +2 versus -4 convention.
