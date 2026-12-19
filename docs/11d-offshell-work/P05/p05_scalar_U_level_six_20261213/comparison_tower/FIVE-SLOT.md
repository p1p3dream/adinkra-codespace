# Repeated-head obstruction at five slots

Continue [SPIN-JET517](SPIN-JET517.md), with the same strict, covariant
free-deletion hypotheses. This raises the floor to at least

    rank_T C >= 560 · 65536 = 36,700,160.

The proof includes a size-independent multiplicity test. All depths
refer to the J filtration of the actual vertex module. No integer
grading on the quotient is needed.

## Five slots of the primitive 11-form

The unique 4224 in the primitive exterior eleventh power of the spinor
has a **nonzero** five-slot projection on 4224. Here are explicit
integers. Use a spinor with five-bit hole mask m (weight +1 at an
empty position and -1 at an occupied one, doubled coordinates).
Order exterior products by increasing masks. A word is a 32-bit
indicator of the masks present.

The [two integral tensors](ten_slot.tsv) are highest vectors A and B
of weight 33333 in exterior degrees 11 and 5. The construction
[solves for highest vectors](ten_slot.rs) by permutation reduction
and modular elimination. Crucially the [separate audit](ten_slot_audit.rs)
checks the actual integers, not the lifting algorithm. The simple
raises move an occupied hole one position to the right into an empty
slot, or remove the final hole (annihilation times parity). The
spinor transpose pairs complementary masks, with sign given by
reversed exterior order, a minus per letter, and the wedge shuffle.
The audit checks all five raises and symplectic contraction, rejecting
sign changes and omissions. Both primitive multiplicities are one
by [exterior recursion](ten_primitive.log).

In the orthonormal wedge basis for the compact form, with e denoting
the six-letter word 946176, the [exact dot product](ten_slot_audit.log) is

    < A, B wedge e > = -16.

Thus the contraction reads a nonzero component in the indicated
irreducible. No assumption of independent generic projections is used.

## Two scalar copies

Suppose the multiplicities of the scalar, 165, 330 and 1408 are
**all two**. Then there must be at least **four** copies of 4224.

To see this, take scalar representatives at depths l<=k. If the
invariant bivector acts by zero there, both leading forms are
primitive. Equal depths would need two primitive occurrences on the
head at one depth, impossible by PAIR-GATE. At distinct depths,
both pair types occur at l-2 and k-2, both 1408s at l-3 and k-3.
The deeper scalar is killed by J², so k>=8. The earlier scalar
is killed by J^5 by the five-letter calculation of DESCENT509 §2:
the scalar part of its two-letter image now vanishes, and the same
pair and triple counts apply. Thus l>=5. Neither 1408 is in the
head, so both depths are from 4224, forcing (5,11). Injectivity in
DESCENT509 §3 and the ten-space splitting give l>=6, a contradiction.

Hence f0 acts as a nonzero nilpotent pair. The argument of
[DESCENT509 §2](DESCENT509.md) through the gap test applies
verbatim, omitting the use of the 1144 count: a gap greater than
two requires l>=6, impossible for primitive depths of gap greater
than two. At gap two, k>=8 and l is 11 or 13. The triple projections
of the earlier scalar already use both 1408s away from the head by
the dual transfer in RETURN330. Thus Y=4224 and l=11.

Let phi be the earlier scalar functional. It is in both the image
and kernel of f0* on the actual dual. So are all its charge words.
The 4224 projections obtained by applying five and eleven letters
to phi are nonzero and independent: their depths as functionals
are 6 and 0 respectively, by the leading tensor computation above
and generation. On the 4224 multiplicity space both rank and
nullity of f0* are therefore at least two. This proves the claim.

## Remaining tests and coverage

The [sieve](ten_sieve.log) classifies the rows in the independent
[price enumeration](ten_next_band.log), which matches all survivors
of the [direct enumeration](ten_band.log) over 510 through 659.
Only through 559 is claimed here.

* pair: PAIR-GATE. five: the two-scalar test just proved.
* four: one scalar and one each of 165 and 330. The scalar is
  primitive, both pair types are already used below its depth,
  so J² kills the scalar and its depth is at least eight. Thus
  DESCENT509 §1 requires a 1144, missing here.
* axis: all singlet harmonic degrees distinct, one without an
  adjacent degree. The first derivative has a zero row, contradicting
  the nonzero singlet spectrum as in BAND497. Only a 660 package
  can give eigenvalue zero by ten_singlets.log.

This leaves only 550 (tagged open by the sieve). The axis degrees
are 3377. On the whole M, the first doubled coordinate is at most
14: the simple contributes at most 8 and the packages at most 6.
Consequently f0 kills the entire degree-seven harmonic isotype.
In fact it kills the extreme weight space: every invariant pair of
spinor letters uses one positive and one negative letter for this
coordinate, and anticommutation permits the positive one to act
first. Equivariance extends the vanishing from the highest vectors.
Thus the degree-seven block costs at least four in determinant order.
The degree-three block costs at least two by nilpotence and parity.
Any crossing costs at least eight. This contradicts order four
(two unit packages give the four nonzero eigenvalues).
