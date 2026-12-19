# No free discarded image containing the one-flip row J

**Scope.** In the characteristic-zero ordinary comparison of
[MIXED](MIXED.md), for the homogeneous weight-two outputs of
[ORDER2](ORDER2.md), no list containing 302016 has free image at
the momentum origin. This closes the last pair left by
[JLINKS](JLINKS.md), not all lists, other gauge presentations,
higher orders or strict off-shell irreducibility. It changes none of
the 256 nonzero-null wave states, the 583 ordinary origin comparison,
the 329273 matched-image defect or the ordinary +2 versus raw -4 sign
convention. No kinetic assumption is added.

For coverage use [JLOW](JLOW.md) for each of 5280, 28512, 45056,
91520, 160160 and 3520, [J10240](J10240.md) for the nonpure 10240
pencil, and the cases in JLINKS and its references for the other
companions. The remaining list is J and **just** U+tV of type 1408,
finite t. The literal t=63 was excluded in [JNORMAL](JNORMAL.md).
The lower bounds below are not monotone in new equations.

## 1. Scalar requirement, including possible extra kernel

Use the notation X=E+2+Z of JNORMAL. In particular only the excess
Z can change the baseline 14 scalars required in M0. Work at a place
above p=2147483647. The rank conditions, including all rank strata
needed to keep the character and finite lifts, are constructible
over the rationals. A complex counterexample to the necessary tests
would therefore give an algebraic one. Upper bounds on kernel size
at reduction apply to that point via minors, not conversely.

For nontrivial types Z is bounded by the corresponding intersection
with ker G. Use the [G-LOW](G-LOW.md) factor groups at z=-1/t,
including the previous nonliteral column divisions. If t reduces to
zero, U alone is injective there on all nontrivial intersection
positions. If t has a pole, use the zero root, not the literal pure
line. The two extra trivial slots have scalar price zero.
[jexcess](jexcess.rs) uses nonnegative combinations of B5 rows of
**zero baseline**, retaining every excess type except those forced
to zero by strictly negative cost with no positive costs. It checks
the costs by interlacing and an alternant. [jmargin](jmargin.rs)
prices the survivors for the scalar row; nine of the 111 groups
have negative prices [log](jmargin.log).

* At z reducing to 0 or -1/63, [twelve additional tests](jnegative.txt)
  address every remaining negative position. The
  [integer reader](slopes36960/src/bin/jnegative.rs) uses the G-LOW
  column division on 1408 only, with nonzero small parameter 1/t or
  63/t-1 respectively. In all twelve cases the first deficiency drops
  to zero after one division ([0](jnegative0.log), [1](jnegative1.log),
  [2](jnegative2.log)). In particular no rank upper bound is inferred
  from a modular deficiency. All negative positions are absent there.
* Each of the other seven groups contains just one nontrivial position.
  In the operator on the surviving space of [g_pencil](g_pencil.rs)
  the corresponding squarefree factor divides the characteristic
  polynomial only once: [jrepeat](jrepeat.rs) takes its gcd with the
  quotient and gets 1 in all seven cases [log](jrepeat.log). Thus
  even over the algebraic closure each such eigenvalue has eigenspace
  dimension at most one. Scalar prices are -1 except for 73111 at -2.
  No assumption that a whole factor is linear or irreducible is used.

Hence at least **12** scalars are required for every remaining slope.
At the two exceptional symbol residues 27 and 1899/35 neither
-1/t is in any group, by direct evaluation in jmargin; at least
**14** are required at each. [Guard](jguard.log) reconciles the
factor keys, division requests, ranks and row shapes.

## 2. High slots at every finite reduction

[JHIGH](JHIGH.md) already removes theta 25 and 27 for all finite
characteristic-zero t. If t has a pole, the leading I3 determinant
is a unit after dividing the pencil by t and the required count is
14; JHIGH suffices. At finite reduction we further remove theta
23 and 21, including at both exceptional symbols.

Use the same full symmetric jet space. Order r contributes invariants
of theta degree d+2r, including momentum traces. Counts from
[23](j23count.log) and [21](j21count.log):

    d   B3,I3 multiplicities by order        total  corrections  minor
    23  1,1  2,3  3,5  0,3  0,0               18       4          14
    21  2,1  2,3  4,7  4,6  0,3  0,0          32       6          26

At positive orders the incoming ranks, computed by the same exact
high Koszul strands as in JHIGH, are 2,1,1 and 2,1,3 respectively
(remaining zeros omitted). Lift each independent leading gauge
by the actual incoming map; different orders give independent
corrections by the lowest term. No condition on unknown corrections
is discarded by omitting output equations.

Input bases: [23](j23input.rs) and [21](j21input.rs) with their core
readers. At 21 compress by signed Weyl permutations stabilizing the
chosen highest weight. The reconstructed vectors are tested against
all five lowering equations on the full monomial space. Their
independence and matching character dimension, not the compression
assumption, give liftable bases by unit pivots. For outputs use the
[23 transpose](j23read.rs) on [chosen addresses](j23probe.log) or
the [21 transpose](j21read.rs) on weight-compatible addresses.
The latter need not span: it supplies only minors. At 21 include J
as c(15)c(31) on the Cartan extreme by [PENCIL](PENCIL.md). At 23
use only H. Transpose contractions by exterior insertion, undo
momentum multiplication by removing one occurrence, and transpose
the Lie derivation with the *source* tag multiplicity. Accumulate
paths from the last letter back to the first. [Adjoint control](jbranch.log)
checks 14443 coefficients in both directions, including repeated tags.

Each retained row stores a pair of coefficients per column, evaluated
as first plus t times second. The [finite test](jfinite.rs) selects
maximal minors in [23](j23read.log) and [21](j21read.log); in both
cases their polynomial gcd is 1 [log](jfinite.log). The
[independent audit](jfinite_audit.rs) uses reverse pivots on new
evaluation points, enough for the full matrix-size degree bound,
tests a repeated-row mutation, and finds 1 in the span of polynomial
shifts [log](jfinite_audit.log). This part needs only finite
**reductions**: it asserts nothing at the projective point at infinity.
The minors and corrections exhaust the homogeneous lift spaces, so
no leading constant survives at either degree.

For nonsingular I3 symbol the bound is now seven G slots (degrees
6 through 18 even, with the degree-12 jet cap of SCALAR-JET), two
possible Cartan cycles and two I3 bottoms. Thus **11 < 12**.

## 3. Singular I3 symbol

The only possible reductions of genuine symbol roots are the two
distinct roots in JHIGH. Use the Lefschetz decomposition of GD-ORIGIN.
The target 1408 has the same V13 + V3 strings as I3. The two
contractions commute with lowering f and have weight -2. Equivalently
they are lowest components of sl2 type 2, so only string lengths
differing by at most two couple. On either equal string the operator
is a multiple of f. The theta-5 read on I3 alone vanishes only at
27 in reduction; hence an actual singularity reducing to 27 kills
V13, and one reducing to 1899/35 kills V3. We do not need the roots
as rational numbers.

**27.** B3 V11 maps injectively into V13: the theta-27 U read is
240, V has no B3 part, and the lowest map is multiplication by
the square of the low variable. No other surviving arrow can cancel
it: I3 V13 is killed and the short strings cannot reach that target.
On B3 V5 the J symbol alone leaves at most two vectors: a nonzero
lowest weight -2 component maps to V3, V5 or V7 with bottom kernel
of size at most two. [Check](jbranch.rs) at theta 21: 32 minus
raising times lowering kills V11 and multiplies V5 by 27, and the
projected J read is 216. J kills I3. Even allowing cancellation in
the short target, project the kernel to B3 first and then count
*only pure I3* in its kernel. This gives at most 2 + 9 (V13 through
theta 19) + 1 (V3 bottom) = **12 < 14**.

**1899/35.** At theta 19 use the first jet. [Full counts](j19count.log)
give four scalar constants and eight vector corrections at theta 21,
four B and four I. Use [the matrix](j19jet.log) after deleting the
H row 27168504291. At this residue a seven-minor is 1091706247
[jfinite audit](jfinite_audit.log). Correction rank is at most four
in characteristic zero, for two independent reasons:

1. Three independent pure I columns kill every retained row exactly.
   [Integer check](j19vanish.rs) lifts their highest tensors with
   denominator 17, checks all lowering equations and transposes both
   ordered H symbols over the integers. All twelve entries per anchor
   vanish; the deleted row gives nonzero controls for both
   [log](j19vanish.log). J kills I and corrections cannot reach order 0.
2. The incoming gauge has a vector with nonzero B component there:
   on the Cartan strand the two B2 vector sources at theta 22 lose
   only one to the spinor at 23, by exactness. Its full incoming
   image supplies a fourth independent correction in the kernel.

Thus the projection to constants has dimension at most 4-(7-4)=1.
Through theta 17 allow six G slots, both Cartan cycles and four pure
I slots (V13 bottom and V3 at 13,15,17). With theta 19 this is
**13 < 14**. Dropping the row only weakens the necessary test.

### First-jet provenance

The original [prefix](j19first.log) stopped at the sparse work guard
before the last input block. Use [j19prefix](j19prefix.rs) for just
the eight complete columns. The missing block was **not** a zero.
For the four vector I inputs use [j19couple](j19couple.rs). Three
come by symplectic lowering of the theta-23 vector inputs. For a
fourth, start in the independent 53111 component from
[j19low](j19low.rs), couple along the vector weight string using
paired opposite roots, and normalize each new component against
the previous one by simple lowering. This is a construction aid:
the completed four vectors pass all five full lowering tests and
four independent pivots, matching the separate Weyl count. These
checks suffice without assuming an identity for the recursion.
No guard was raised. All numerical programs are Rust 2021 optimized
with checked overflow; jnegative uses the locked release package.
