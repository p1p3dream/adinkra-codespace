# The free-deletion floor through 440

For a nonzero strict Spin(11)-covariant free quotient of the ordinary
incoming N, in the momentum germ of [TEN-GATE](TEN-GATE.md), even without
integer grading,

    rank_T C >= 440 · 65536 = 28,835,840.

This concerns the proposed module removed, before any wave test.
It is not a field count for a retained theory or proof of existence.

Read [PAIR-GATE](PAIR-GATE.md) for the corrected scalar proof through
D=330, including depth three. [SPIN12-GATE](SPIN12-GATE.md) forces
some head type to occur at least twice in M.

[Streaming screen](ten_band.rs) walks Dynkin labels, forms the full
odd half-spin exterior character and inverts B5 branching. It intersects
integer intervals for the trivial multiplicity with all price conditions.
The [log](ten_band.log) goes through 660; only 331 through 440 are used
here. [Independent enumeration](ten_band_check.rs) checks all inventories
through 440 against the previous opposite half-spin price table, with
[identical survivors](ten_band_check.log). Apply nonnegative branching,
scalar <= spinor, vector <= 320, and the repeated head. Columns below
are B5 multiplicities:

    D      1   S   1408 4224 28314 462 47190
    341    3   3     2    2    2    0    0
    352a   4   4     2    2    2    0    0
    352b   1   1     1    2    0    0    0
    363    2   2     1    2    0    0    0
    372    1   1     1    2    1    1    0
    383    2   2     1    2    1    1    0
    440    1   1     2    2    1    1    0

PAIR-GATE, scalar <= 1408, removes 341,352a,363,383. At 352b and
372 the sole scalar must be at depth at least nine by TEN-GATE.
It is primitive and needs a 1408 away from the head. Thus Y=4224,
scalar depth eleven. At 352b the three-return determinant of RETURN330
applies even to the actual module: all three other channels are absent
from M. No two-letter return to the repeated 4224 is possible,
contrary to the nonzero f0 on a generating lift.

At 372 the first layer must contain 17160 and 37752 by TEN-CASIMIR.
It cannot also contain 28314: 83226 exceeds 8·4224+128·372=81408.
The 462 is killed in the first layer by the incoming gauge relation
of SPIN12-GATE: multiplication of the Cartan square by one spinor
surjects onto the Cartan cube, so the dual-letter relation on that
square is nonzero, and the slot is simple. The discarded 1408 generator
cannot contribute modulo J²M. With no 47190, only 4290,17160,37752
are possible. [CARTAN-ANGLE](CARTAN-ANGLE.md) then contradicts the
required 28314 anywhere in M.

The sole arithmetic possibility at 440 has X the restriction of the
sum of the three-form and the traceless symmetric cube. The proof
does not exclude it, and the one-head step cannot simply be imported.
