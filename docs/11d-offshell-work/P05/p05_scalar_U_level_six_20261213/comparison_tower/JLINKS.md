# Joint constraints with the 302016 row

Use the [ordinary free-image hypotheses](MIXED.md) and [inventory](ORDER2.md).
J = 302016. P denotes any of 24960, pure 1408 or pure 10240 (0:1).
Write H(t) = U + tV for a 1408 line with nonzero first coordinate,
T(c) = D + cC for a 4224 line with nonzero D component in
[Cartan coordinates](CARTAN-COORDINATES.md), and L for 36960 at 5:1.
This note excludes, in addition to J, the following pairs:

| additions | test |
|---|---|
| H(t), P | G restored |
| H(t), L | G restored |
| P, L | two-position separator |
| P, T(c) | four-position separator |
| H(t), T(c) | simultaneous slopes below |

Only the last line at the literal t=63 uses lower multiplicities;
do not extend that part by monotonicity. An additional independent
row there is covered by the other cases, [JLOW](JLOW.md),
[J10240](J10240.md), [J369](J369.md) or [CARTAN-THREE](CARTAN-THREE.md).
Together with [GD-FLIP](GD-FLIP.md), the pure-source splitting and
the single-row test [SCALAR-JET](SCALAR-JET.md), this leaves **J with
just H(t)** to test among lists containing J. In particular an entire
1408 plane contains H(0) and P. Repeated dependent rows make no change.

## Common coordinates

Use the 19 positions, paired last signs, and the literal pencil
rows of [JLOW](JLOW.md). For H(t), P, [exact elimination](jpure.log)
on the full ker J coordinates puts G in the constraints in all 57
cases [source](slopes36960/src/bin/jpure.rs). Include both halves of
P in the horizontal span of (U,V); any (a,0) in that span forces
a to vanish on a solution. When P=V just impose both U and V.

For the other pairs [jlink](slopes36960/src/bin/jlink.rs) uses the
same ordered string kernel, rational lift and point signs as JLOW.
The pivot columns of stacked G and U have size k + extra, where k
is the full kernel multiplicity of G on Y and extra is the additional
kernel of J. As all rows annihilate the incoming and ideal directions,
these columns form a section on Y. The [bank](jlink.log) tests the
strings, J equations and G rank on the section. Read five as 5 row0
+ row1; pair as (C,D) = (row0 + 8 row1, row1) with the same mask.
[jlinks](slopes36960/src/bin/jlinks.rs) checks the section pivots
and takes pure constraints from (D,C) and/or (U,V), adding all derived
constraints in both halves until stable or G is forced. This is
necessary even for independent parameters. No relative scaling of
two independently echelonized anchors is used.

[Output](jlinks.log) gives pairs (possible extra rank of G, residual
dimension bound), for P in order 24960,1408,10240 then H(t), each with
L then T(c). Add the first bound to the support **inside** ker G
from [MIXED-LOW](MIXED-LOW.md) and [CARTAN-PAIRS](CARTAN-PAIRS.md).
For P,L the latter is empty; for P,T(c) it is at most 60000
([anchor totals](check_more.log), scope 1 columns 3 and 5 attained
at 60000 in [the six block](mix-6.log); [24960](check_extra.log)).
The respective added sets are {44400,62220} and {11111,22000,40000}.
H(t),L restores G outright. Restoring G allows the previous
[G detector exclusions](GD-HOOK.md) by equality of saturated kernels.

## The two simultaneous pencils

Possible extra positions are 11111,22000,40000,42000,62000. For the
intersection with ker G use the 15 support groups in [check_low](check_low.log),
scope 1 and 1408. Take the union with the five positions. With no
intersection the five alone suffice and are contained in the first
union. For t not literally 63 the six removals of MIXED-LOW apply
to the intersection only. [Character checks](jlinks_check.log)
give strict negative costs on the P,T(c) support and 13 of the 15
unions. The two remaining factors are z+2063815453 and z+2113396605
for z=-1/t. Both require a new check at 42000.

[Exact section and modular check](slopes36960/src/bin/jresidue.rs)
uses the horizontal constraints and H(t) on the 28 section columns.
[Results](jresidue.log): full rank at the first residue. At the second
there is one missing pivot. For t != 63, if a combination of rows
vanishes identically at 63, its derivative also annihilates a solution:
divide that combination by t-63 in characteristic zero. Include these
rows before specialization; now rank 28. Other positions need not
be removed. The preliminary jdiscs diagnostic is invalid: integer
normalization after residue reduction need not preserve modular rank.
None of its results are inputs.

**Independent check without horizontal iteration.** On 42000, C factors
through G of rank two here. Two C columns (4,9 zero based) are
independent, so allow an arbitrary two-vector h and require

    H(t) v = 0,    D v + C[:,4,9] h = 0.

This relaxation is necessary for every c, even if c has a pole on
specialization. [Border reader](slopes36960/src/bin/jborder.rs)
and [receipt](jborder.log): 602 by 30, modular ranks 30 at the first
residue, 29 at 63. The recorded exact kernel z at 63 has nonzero
coordinate 27. Replace column 27 by (V z_v,0); rank at 63 becomes 30.
Indeed before dividing, substituting the column M(t)z multiplies
each maximal minor by z[27]; that column is (t-63)(V z_v,0).
Thus **away from literal 63** the divided matrix has the same rank.
As in MIXED-LOW, specialize simultaneous vanishing minors at a prime
over 2147483647. Everything here is on the fixed rational section,
with integral equations before specialization. No independent choice
of residue is made for different types.

[Remaining costs](jface2.log) for P,L and the two reduced unions
are strictly negative. Both [first](jlinks_check.rs) and [second](jface2.rs)
readers check their linear combinations by interlacing and Weyl
differences. They avoid the Tor types. Thus the actual multiplicities
cannot be nonnegative unless X is empty, impossible by positive Tor
and torsion-freeness. No failed separator search is used.

**Literal 63.** The coefficient at B5 (8,6,6,4,0) is zero on all five
extra positions. Inside ker G, J and C vanish; the intersection is
exactly the original G,D,H(63) kernel. Its two positive contributions
are at most one each, and the exact negative contributions are two
and one by [last63](last63.log). The total is at most -1.

This is a local characteristic-zero obstruction for the specified
linear quotient class. It neither rules out arbitrary gauge complexes
nor decides strict off-shell irreducibility. The 256 nonzero-null
states, 583 ordinary origin comparison and 329273 matched-image
defect stay distinct. No change to ordinary +2 versus raw -4.
