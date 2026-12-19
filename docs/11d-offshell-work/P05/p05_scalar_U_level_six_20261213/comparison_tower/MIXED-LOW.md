# Adding a 3520, 10240 or 1408 to the Cartan pairs

Work in the ordinary local strict linear problem of [MIXED](MIXED.md),
with [the two-letter conventions](ORDER2.md). Use G for the Cartan
differential, B and D for the second rows of 36960 and 4224 in
[CARTAN-COORDINATES](CARTAN-COORDINATES.md). These results concern
the freeness at zero of the **discarded image**. Rows are specified
by their joint generic kernel: replacing G by the pure 36960 detector
or by 274560 does not change that kernel.

| generic tests included | additional test | exclusion survives more rows? |
|---|---|---|
| G,B | 3520, any 10240 line or any 1408 line | yes |
| G,D | 3520 or any 10240 line | yes |
| G,D | any 1408 line except 1:63 | yes |
| G,D | exactly 1408 at 1:63 | only if the two specified lower multiplicities survive |

A plane contains a nonexceptional line. The final row does **not**
follow from the isolated 1408 decision. In particular this table
does not rule out G,D alone. Nor does it prove general irreducibility
or decide extensions by more general gauge complexes.

## 1. Base spaces and the extra rows

Use [PLANE36960](PLANE36960.md) for the generic parity-axis frame,
the highest systems, and the necessary extension of the character
of the ordinary kernel M if the quotient is free:

    Res M(0) = F X + Res(55 + 32 + 1).

Here F is the charge spin module, X the kernel on the multiplicity
space Y, dimension 5146 times 65536 before the test. In each dominant
D5 type (one sign stored), let n be its raw cubic multiplicity, m
its multiplicity in Y, r the modular lower rank of the base tests,
and k=m-r. The base receipts are [G,B](plane36960.log) (scope 0)
and [G,D](g42.log) (scope 1). There are respectively 29 and 79
positions with k positive. Any new rows restricted to the modular
base nullspace give additional lower rank on the original stacked
system. The base nullspace need not itself lift. Indeed the string
systems have independent rank controls on the raw dimensions, hence
their solution spaces admit integral bases locally at the prime.
Rank of the entire evaluation after reduction cannot exceed rank
in characteristic zero. Use this on each homogeneous family;
no zero read is inferred from a missing rank.

The [reader](mix_support.rs) extends the raw word dictionary to
4790 entries and verifies the integral reconstructions with denominator
116121600 as before. Use the extra highest functionals function3520,
row1408 and row10240 with the archived point pairing. The complementary
index sign per slot is (-1)^popcount(mask AND 21). Generate common
words in each pencil from the lowest point vector, allowing one, one
and two crossings of the fourth simple root, respectively. Use 4,4,8
probes. Necessary rows suffice until section 4.

[First block](mix_support.log) uses mix_support.txt; the final
committed meter is 14949066, through first coordinate 4. The next
elimination hit the unchanged cap and contributed no row. For the
rest, [the short-circuit reader](mix_rest.rs) stops at full possible
rank and uses implication for stacks containing such a block.
[5](mix-5.log), [6](mix-6.log), [7 and above](mix-7.log) are
disjoint, with matching text inputs. The [join](check_more.rs)
checks all raw multiplicities, base ranks and 108 required slots
[log](check_more.log). In order the columns are 3520, two 1408,
two 10240, the two planes and all five. For these individual anchors
and stacks the union of allowed supports is

    (6,0,0,0,0), (10,0,0,0,0), (10,2,0,0,0), (11,1,1,1,±1).

Add the B5 multiplicities at (2,2,2,2,0) and (5,5,3,1,1).
The prices are -1,-2,-1,-4 respectively (both signs counted in
the last price). There is no Tor correction here. Thus X=0, impossible
by torsion-freeness and positive Tor of N. The rest of the proof
handles arbitrary lines not tested by those anchor ranks.

## 2. Projective slopes, including nonrational ones

[Coupled pencil reader](low_pencil.rs) forms the actual paired
columns at each of the 108 positions for both types. Each probe
uses the **same** output and theta coordinate on the two sides.
On the modular kernel of the base use k columns independent for
the first row U. For the line x U + y V the joint rank is at least
r plus the rank of this restriction. Row-reduce the horizontal
matrix on these columns, obtaining

    [ I   T ]
    [ 0   C ].

The first row alone is injective there, so failure requires y nonzero.
The remaining kernel is an eigenspace of T with eigenvalue -x/y inside
ker C. Close the constraints C under right multiplication by T until
stable. The logs give the operator induced on the surviving space
in free-coordinate order. The implementation can stop when horizontal
rank reaches 2k; it checks that the restricted pure constraints have
the required rank, even after discarding nonselected columns.
Inputs mix-0,4,5,6,7.txt partition the 79 weights. The logs
[0](low-0.log), [4](low-4.log), [5](low-5.log), [6](low-6.log),
[7](low-7.log) contain all 216 tests.

Why this bounds simultaneous support **over characteristic zero**:
any stated collection of deficient types is a closed determinantal
condition on a single projective line, defined over the integers
localized at 2147483647. Use maximal required minors on the original
stack, before modular pivot choice. A characteristic-zero point
implies an algebraic one, which specializes by primitive projective
coordinates at a prime of its number field above this prime. All
rank upper conditions persist together, possibly over a residue
extension. Thus a common nonzero multiplicity requires the same
eigenvalue across those types in the algebraic closure. We never
infer a characteristic-zero kernel from a modular rank drop.

[Factor checker](check_low.rs) computes each characteristic polynomial,
checks it by determinant evaluations at degree plus one distinct points,
removes repeated factors, and splits by pairwise gcds. The resulting
coprime pieces need not be irreducible: all their roots obey the same
support test. For each piece seek a nonnegative sum of B5 multiplicity
rows avoiding the Tor types, strictly negative on the entire allowed
support, pairing last signs. Every accepted sum is verified using both
inverse interlacing and the short-root Weyl difference.
[Greedy results](check_low.log) give 18 strict certificates in 20
cases. A failed search is not an inference. [Exact pivoting](cone_low.rs)
gives the nineteenth: [four prices all -1](cone_low.log) on the piece
z+128420949. The only remaining support has 31 positions, scope 1
and 1408, piece z+2113396605. This residue corresponds to 1:63
but is not by itself an exact slope decision.

## 3. Six characteristic-zero constraints

For that last support, remove six positions:

    (2,2,2,0,0), (3,1,1,1,1), (4,2,0,0,0),
    (4,2,2,2,0), (5,3,1,1,1), (6,2,2,0,0).

[Exact reader](slopes36960/src/bin/sixtythree.rs) reconstructs
the raw integer string bases, checks the strings, and solves the
base equations over the rationals. Choose k independent columns
for U in this kernel. The case y=0 is already full on the slice.
Otherwise every pure row (0,c) in the horizontal row space forces
c v=0. Restrict both maps to that common nullspace, repeat and
retain the same slope. The six reductions end with one column
each, on which U + 63 V vanishes and V is nonzero. Logs by first
coordinate: [2](sixty-2.log), [3](sixty-3.log), [4](sixty-4.log),
[5](sixty-5.log), [6](sixty-6.log). Thus all six positions disappear
for every slope other than the literal 1:63. This is not an inference
about the rank at 1:63.

[Final join](final_low.rs) checks the six base dimensions against the
character. Its fixed positive combination, divided by two as in the
code, gives prices at most -1 on all other 25 positions
[log](final_low.log). Other diagnostic rows in that file are evaluated
at the full upper bounds; their signs alone cannot prove exclusion.

## 4. Exact 1:63, with no extra equations

The modular eigenspaces give upper bounds at this fixed rational
slope. On their support the B5 multiplicity of (8,6,6,4,0) is

    X(7,3,1,1,1) + X(8,2,2,0,0) - X(10,2,2,0,0) - X(11,3,1,1,1).

Use one sign for notation, the common multiplicity for the two
conjugate types. Each positive term is at most one. Now the **lower**
ranks of the kernel matter. [Integer test](slopes36960/src/bin/last63.rs)
gives raw dimensions 6 and 1, quotient dimensions 4 and 1, and
stacked ranks 2 and 0 over the rationals at the two negative
positions. It substitutes the entire computed kernel, and reversing
the sign of 63 changes the ranks to 4 and 1 [log](last63.log).

For this inference the probes must be complete. The 36960 and 4224
generations are proved in PLANE36960 and PLANE4224. For 1408 the
D5 components have highest weights (3,j,1,1,±1) with j=1,3.
The lowest first-four sums are -6 and -8. All B5 words there use
at most one crossing because the sum never decreases under positive
raises. The truncated dimension is 12+64=76 from
spinor times (bivector minus vector), by the gamma-trace splitting
or the spinor tensor rule. The 76 independent words found modulo
the prime therefore span in characteristic zero; the 72 independent
D5 raises plus four probes span this truncation as well. Induction
in root order gives generation. Identical words apply on both
copies, and the precise anchored combination is used. No completeness
of 10240 probes is needed.

Thus the two negative multiplicities are 2 and 1, giving at most
1+1-2-1=-1. [Sign and character check](audit_last63.rs),
[log](audit_last63.log). This step does not survive arbitrary extra
equations: if a required kernel direction is removed, redo the
argument or use a different separator.

Build standalone readers with optimized Rust 2021 and overflow
checks. Use the locked release Cargo package slopes36960 for the
two exact readers, passing the indicated first coordinate to
sixtythree. All ranks concern the stated operator family, not
a new wave computation. No change to the distinct 256, 583 and
329273 scopes or to the +2 component and -4 raw conventions.
