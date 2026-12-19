# First-layer transfers and the degree-ten head

Continue [SEVEN-SPARE](SEVEN-SPARE.md) at 311 undecided supports for
a nonzero strict free deletion from the ordinary incoming module.
All tests are necessary only. They are valid for the ungraded local
problem in characteristic zero. The old all-pairs calculation is
not an input.

One clarification to the prior note: for the weaker 2 delta bound
use beta **projected to the dual of the ceilinged space** of
dimension r>=t-delta. This map has rank r. The map E from 20
to 64 has nullity at most t-r by exactness on 20. Its composite
with projected beta vanishes, so r<=t-r. The later proof using
the full invertible beta gives the stronger delta>=t instead.

## 91 two-form cases

The prefixes are 44,43,28,27 (82) and 106,105,78,77 (9). Write
n=6 or 8. The first two packages have transverse tails 2200 and
2000 at height n, the next two have 3111 and 1111 at n-1.
All remaining packages start below n-1. By interlacing the top
at m=n+8 is

    x0 G2 + (x1-x0) G1 + (x0-x1) G0,

where x0,... index positions within the list. Thus x0=x1=t>0.
One level lower the entire layer is

    (t-x2+x3) S + (t+x2) Z + t W.

In particular W is tight. The two-form proof in
[FORM-TOPS](FORM-TOPS.md) uses only these two layers, the fixed
square and the head ceiling. No dual line can miss W: the two
remaining channels kill its third exterior word, giving a
charge-killed covector above height three. Thus every forward
line misses W. The same short-word argument and fixed-label
preimage bound then require at least 92t second dimensions
where at most 54t are possible. No assertion that such a bound
applies to a general mixed two-form top is needed.

The [first read](ten_seven_form.log) emitted 67 records before
an overly specific expectation that every matching top began at
44 failed at 106. [Continuation](ten_seven_form_tail.rs) preserves
those records by ID and covers both heights. The [independent
prefix test](ten_seven_form_check.rs) checks the formulas on the
package columns themselves without using the ray enumeration.

## 26 prefix trees

Use [the highest-pair criterion](ADJACENT-BLOCKS.md) in both
orientations. The permitted channels for a sign pair form an
upward set: flipping the first remaining minus to plus preserves
dominance and both relevant prefix comparisons are monotone.
Thus they connect to the all-plus root. Use this as the parent
rule, charging the [joint loop cost](SEVEN-CHILD.md) wherever
possible, otherwise the edge cost with all common feeders.
[Prices](ten_seven_hit.log) need only sign 0 (all channels) and
sign 1 (first plus or all last three pluses). The [checker](ten_seven_hit_check.rs)
descends from the highest vertex, rebuilds these two masks and
recounts the common feeders. All reversed-price controls fail.
This leaves 194.

## Extension of the spinor test to height 13

The spinor signature of SEVEN-SPARE gives the same relation on
a dual eigenline when m=13: only the final head test changes.
In particular if the second 3311 capacity is <=2d+z it must equal
2d+z by the mixed and spare bounds. The archived degree-12
annihilation then applies to this line, not to the whole module.

Every vector of maximal descendant length on it is killed by
every charge. Indeed longer words vanish and opposite letters
can act first on the top. Hence this whole last image embeds
in the dual of the head. Its indexed height is 13 minus length.
Length <=9 leaves height >=4 and length 11 would leave height 2.
Both are impossible. For every list the head is a quotient of
Gamma_3=Sym^3(32) minus vector times 32, with odd heights only.
At height 3 its only possible Spin(9) types are 3111 and 3333
(Sym^3 S minus S). Thus length 10 needs a copy of one of these.

Use the [same Clifford injections](six-local/end77/DECISION.md).
At degree 10 take all simple-root lowering images at each tested
weight plus G1 wedged with nine letters. The [first computation](ten_ten_head.rs)
chooses pivots modulo 65521, reconstructs one null covector and
checks it over the integers on every literal row. Project the
eigenline relation H2+lambda H4 wedged with eight letters onto
this null covector. The [second computation](ten_ten_check.rs)
shares the injection conventions but indexes by six missing
letters, builds incidence rows from raises, eliminates exactly
in reverse column order, and uses only the highest relation
tensor, without any orbit choice.

    weight   slots  rank   literal rows   mask    (constant,lambda)
    3111       615   614       1539       10104        (56,0)
    3333        62    61        131       30312        (-8,0)

Occupied spin bits have weight +1. The masks have weights
(0,-2,0,0) and (0,0,2,2), respectively, adding to 3311 to give
the tested weights. The displayed entries do not depend on lambda.
The highest quotient is therefore zero in both types. This does
not require vanishing of other types at degree 10.

[Signed audit](ten_seven_signed_check.rs) tests the pure top,
blade capacities, and 3311 upper bound on the u1=0 face by the
inequality W2(3311)<=2d+z+u1 on the original rays. There are 17
new cases at height 13 and one further case at 15. For the
remaining price at height 14, with d top scalars and c second
scalars, every ray gives 100d+37(c-d)<=11x1 where x1 is package
ID 1. But c>=d by the mixed swap, d>=1 and x1<=8. This leaves 175.

## 18 vector cases

For top scalars and t vectors alone, the Z projection is injective
on the vector multiplicity on **both** sides. Otherwise a line
would use just S, nontrivially by unit injection. The calculation
in [SIX-FACES](SIX-FACES.md) forces every next letter on that S
copy to be zero: B gamma_i skew for each i gives B scalar and
then zero. For a fixed unit q every vector in that copy would
be hit from the top. Its projection there is contained in the
span of q and the nine gamma_i q, dimension at most ten, not 16.
This explicitly allows the additional top scalars. Orthogonality
now requires at least 2t copies of Z. The [package check](ten_seven_z_check.rs)
verifies that only t are available in all 18 cases at heights
16 and 18. The first checker draft unnecessarily assumed the
height-16 prefix; the final check reads the actual height.

The [peak counts](ten_peak.log) are upper bounds before incoming
relations. At maximal height reorder any lowering to act last;
such a term vanishes. Only wedge powers of sixteen positive
labels act on the head. [Character code](ten_peak.rs) computes
both orders of the self-dual tensor multiplicity. Neither these
bounds nor exploratory Hodge, scalar hook or second-hook rows
enter the 18 exclusions: each uses just Z and positivity.
The [signed ledger](ten_seven_signed.log) likewise uses no such
exploratory rows. All numerical programs use Rust 2021 checked
arithmetic.

**157 supports remain undecided.** A support is not a module.
No new statement about strict irreducibility modulo gauge, the
physical 256, ordinary 583 or matched-image defect 329273 follows.
