# One scalar uses both heads in the test for a return

Under [the same assumptions](FIVE-SLOT.md), a vertex inventory with
one scalar and one each of 165 and 330 requires at least three
copies of 1408 or at least three copies of 4224. Thus

    rank_T C >= 595 · 65536 = 38,993,920.

This is a bound on a nonzero free deletion, not on the retained module.

The unique scalar functional is annihilated by f0*. Its primitive
leading tensor uses both pair types, by PAIR-GATE. Thus the scalar
vector is killed by J² and has depth at least eight. Its only two
possible depths are 11 and 13. Both force 1408 on three slots, and
**both force 4224 on five slots**. For 11 use FIVE-SLOT. For 13
the [integral highest tensor](ten_slot13.tsv) is of weight 33111.
The same exterior word conventions give

    < A13, B5 wedge e_56942592 > = 204.

The [modular constructor](ten_slot13.rs) is only a search. The
[independent integer audit](ten_slot13_audit.rs) reads the 13 rows
(degree tag 13) followed by the degree-5 subset of ten_slot.tsv.
It checks all 145065 nonzero terms against all five simple raises,
weight and symplectic contraction, rejects a sign and a deletion,
and finds [3280 nonzero contractions](ten_slot13_audit.log).
The primitive 1408 multiplicity at 13 is one by ten_primitive.log.

Consequently both head types occur in the dual at positive functional
depth inside ker f0*, by applying three and five letters respectively
to the scalar functional. Indeed these operations commute with f0*
and the leading projections read depths k-3 and k-5. For each type
actually in the head there is **also** a depth-zero copy in ker f0*
by dualizing M -> Y. By SPIN12-GATE, f0 is nonzero on some lifted
head, since the lifts generate and f0 commutes with the charges.
For that type nullity at least two and rank at least one require
at least three copies. This does not require both types in the head.

[Rows](ten_sieve.log) after FIVE-SLOT: the new test excludes 560
and the second 592. The two-scalar test removes 570, pair counts
remove 571, 581 and the first 592. At 594 the only axis degrees
are 2 and 4, impossible by the isolated-axis test.
