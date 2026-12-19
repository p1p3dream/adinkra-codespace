# Classification with a Cartan detector and a non-Cartan anchor

In [the homogeneous weight-two problem](ORDER2.md), assume the
equations include a detector with kernel ker G (274560 or the pure
36960 line suffices), and at least one of:

* a 36960 row x:y with x+y nonzero;
* a 4224 row r:s with s-8r nonzero.

Then the only system not excluded as a free discarded quotient is
**ker G intersect ker D**, D the second 4224 anchor. Equivalent
systems are identified by their kernels. This is an upper list,
not a construction. It does not address systems without a detector
or without a second anchor. The [transverse checks](HIGH-GD.md)
are not an existence test for the survivor.

## Six more monotone tests

Use the 29 and 79 supported highest positions of [MIXED-LOW](MIXED-LOW.md),
with the same ordinary comparison and characteristic-zero premises.
On each of G,B and G,D add, separately, one of the following six
additional equations. These are **new joint ranks**, not the minimum
of the ranks of the isolated tests.

| extra | number of possible D5 types with G,B | with G,D |
|---|---:|---:|
| 5280 | 4 | 15 |
| 28512 | 0 | 0 |
| 45056 | 0 | 1 |
| 91520 | 0 | 0 |
| 160160 | 0 | 1 |
| 24960 | 0 | 1 |

The numbers count one last sign only and are upper bounds. The
[symbol constructor](single_add.rs) uses the highest weights in
order2.log and verifies the constructed integer solutions on all
simple raises and vector-ideal relations [log](single_add.log).
For 24960 use row 0 only: the two coefficient directions modulo
the quintic ambiguity give just one operator direction. Nonzero
additional detection on the G,D base proves the chosen direction
does not vanish as an operator. Other directions in that single
operator type differ only by scalar.

[Reader](extra_support.rs) uses the same ordered derivative and
integer reconstruction as MIXED-LOW. For each symbol use actual
descendants of its lowest point vector, with at most one crossing
for 5280 and two for the others. Probe completeness beyond these
necessary constraints is not required. The support bounds are for
the rank of the stack reduced at 2147483647. The extra rank is
computed on the modular base kernel, not interpreted as a stand-alone
characteristic-zero kernel. The five disjoint slices are
[0](ex-0.log), [4](ex-4.log), [5](ex-5.log), [6](ex-6.log),
[7](ex-7.log).

[Join](check_extra.rs) checks the 108 base positions and gives
[separators](check_extra.log) by inverse interlacing and the Weyl
difference. For example the 15-type case uses the B5 rows

    2(20000) + 2(22200) + (31111) + 5(33331) + 5(44422) + 2(53333)

in doubled coordinates. All 15 prices are at most -1, and no Tor
type occurs. Zero support directly forces X=0. In either case the
contradiction with positive Tor of the torsion-free parent is
unchanged by adding equations.

## Why this exhausts the stated family

On ker G the two indicated rows reduce to B and D, respectively,
by [CARTAN-COORDINATES](CARTAN-COORDINATES.md). Including both is
excluded monotonically by [JOINT-ANCHORS](JOINT-ANCHORS.md). A pure
Cartan output, including 137280 by the quintic relation, vanishes
on ker G. Apply the six new tests above and the 3520 and 10240
tests in MIXED-LOW before the 1408 test. The only nonmonotone
1408 case, G,D with the literal 1:63 line, can now be considered
with no other nonredundant equations and so both of its negative
multiplicities survive. A larger 1408 subspace always contains a
nonexceptional line. This accounts for all fourteen types. With
nothing else left, G,B is [the full 36960 plane](PLANE36960.md);
G,D remains open.

All standalone builds use Rust 2021, optimized and overflow checked.
single_add takes a dimension and writes fresh aux tables; do not
overwrite existing files. extra_support takes mix-i.txt, i in
0,4,5,6,7, and check_extra takes no arguments. No strict off-shell
construction or assertion about a global action follows.
