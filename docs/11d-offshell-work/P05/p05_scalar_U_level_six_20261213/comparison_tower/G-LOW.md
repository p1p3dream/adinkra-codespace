# Two more candidates after removing the second-anchor premise

Assume [ORDER2](ORDER2.md), the ordinary comparison and the Cartan
comparison of [SCALAR-JET](SCALAR-JET.md). Include a detector with
kernel ker G, for example 274560 or 36960 on 1:-1. Up to equality of
generic kernels, the only systems left by these necessary tests are

* G plus the second 4224 anchor D;
* G plus a nonempty subset of {45056,160160}.

The latter gives **three lists**, not a claim that their actual
kernels coincide. No one of these four lists is certified free. For
the D case see [CARTAN-PAIRS](CARTAN-PAIRS.md). Here neither second
anchor is required. Generic kernel equality suffices: the targets are
torsion-free, so the kernels are saturated in the same source.

## Base and finite tests

Use [PLANE36960](PLANE36960.md) conventions. F is the dimension-65536
Spin(10) multiplicity factor. The Cartan generic output over one simple
has character

    F (4224 - 462 + 32 - 1) - 2.

The two are the generic Cartan cohomology, trivial on the multiplicity
side. Subtracting from Y gives dimension 88670210. [Character](g_char.rs)
uses Sym³ S minus (V + exterior² V) S for the Cartan cube, and Sym² S
minus V and exterior² V for the square. [List](g_char.txt) gives 126
positions with positive remaining multiplicity k, one last sign stored.
Each line gives doubled weight, k, filler 0, raw multiplicity n and
rank r before imposing the extra rows.

[Bank](g_bank.rs) uses the 36960 difference on eight probes and the
same raw string, point signs, order and integral stencil controls
as [MIXED-LOW](MIXED-LOW.md). It restricts all added rows to the
**same modular kernel**, before taking ranks. [Index](g_bank.log)
records 284623 nonempty rows. [Ranks](g_rank.rs) and [join](g_check.rs)
compare the raw and base ranks to the character in every position.
As in MIXED-LOW, an added rank s gives an upper bound k-s, not
an asserted characteristic-zero nullity. Columns in [rank log](g_rank.log):

    5280 28512 45056 91520 160160 24960 3520 1408[0,1] 10240[0,1]

Use 24960 through the first representative modulo the quintic.
The possible support sizes for the first seven are 18,0,15,0,15,100,5.
[Certificates](g_check.log) give strictly negative combinations for
5280 and 3520. A zero support also excludes any enlargement, by
positive Tor and torsion-freeness of N [proof](JOINT-ANCHORS.md).
An empty separator on a nonempty set is NOT such a certificate.

## Both arbitrary pencils

Apply the [horizontal reduction](g_pencil.rs) of MIXED-LOW to the
two last pairs U,V. For 1408 at zero weight simply retain the type
for all slopes. Else U is injective on k selected columns and the
[remaining operators](g_pencil.log) give necessary eigenvalues -x/y
for x U + y V. The same projective specialization by closed minors
applies, using the full stacks before pivot choices. The y=0 reduction
has at most the exceptional zero weight, excluded by the 33331 row.
[Factor join](g_groups.rs) checks charpolys independently at d+1
points by determinants for size d. It splits the squarefree supports
by gcd, and uses nonnegative B5 weights with no Tor term. The
[log](g_groups.log) gives 110 strict separations on 113 groups.
Only the zero root on each pencil and the root -1/63 on 1408 remain.
Here 63 times 2113396605 is one modulo 2147483647.

**Separate a literal point from its residue disc.** At the zero root
write the pencil V+tU, t=x/y. At the other root write U+63V+tU,
t=63x/y-1. The G rows are constant up to the unit 1+t. Work in the
valuation ring at a prime of specialization. If t is nonzero and in
its maximal ideal, the following divisions certify full required
rank over the fraction field. They do not apply at t=0.

[Exact reader](slopes36960/src/bin/g_lift.rs) rebuilds integer columns
from the lifted strings on [these positions](g_wanted.txt), flag 0
for both zero roots, 1 for the 1408 exceptional ratio. Use m=r+k
columns independent for the U stack modulo the prime. Call the
matrix A+tB. Keep independent columns of A chosen modulo the prime.
If these already number m, we have a unit minor. Otherwise verify
the same rank by exact integer elimination. For an integral basis
matrix H of the rational kernel of A (primitive columns suffice),
append B H to the retained columns of A+tB. Indeed these are the
columns (A+tB) H divided by nonzero t. Thus full rank at the end
implies full rank before the operations. All new entries are integral.
Repeat; this proof needs no inference of exact nullity from modular
nullity. One case, 1408 at (6,0,0,0,0) over the zero root, needs two
rounds: 4,1,0. All 134 tests ended in a unit minor
[0](gl-0.log), [1](gl-1.log), [2](gl-2.log).

[Audit](g_audit.rs) verifies the list and the initial deficiencies,
and deletes just those tested positions when the local parameter
is nonzero. The 100,32,100 sets drop to 39,20,39. All three now
have strict negative separators, priced both by interlacing and the
short-root alternant [log](g_audit.log). Therefore only literal
pure 1144 rows (0:1) and L = 1408 at exactly 1:63 need further tests.
As in MIXED-LOW one can use an algebraic coefficient point even for
a complex counterexample: impose its simultaneous rank conditions
and the open exclusions of the two literal slopes over the rationals.

## Literal intersections

Write A=45056, T'=160160, P for any of 24960, pure 1408 or pure
10240. [Stack](g_joint.rs) computes in order on ker G:

    L, (A,T'), (A,L), (T',L),
    (A,P), (T',P) interleaved by P, then (L,P) for each P.

[Log](g_joint.log) and g_audit give zero upper support for all eleven
pairs after the first two columns. For G,L alone the support bound
is 32. On it the same B5 coefficient 86640 of MIXED-LOW has at most
1+1 from 73111 and 82200. The rational kernels at (10,2,2,0,0)
and (11,3,1,1,1) already proved for **G,D,L** are contained in the
G,L kernels, hence contribute at most -2-1. This gives at most -1
without assuming the two kernels equal. The reversed sign loses the
lower certificate. If only G and pure 1144 rows remain, apply the
disjoint-source argument of [CARTAN-COORDINATES](CARTAN-COORDINATES.md).

For A and T' separately and together the upper bound on X is precisely
F, including multiplicities. This does not force X=F. [Finite check](g_floor.rs)
tests all nonzero integral subvectors with paired signs by descending
interlacing on F X plus the Tor correction 55+32+1. Exactly 953 of
165887 meet this necessary test [log](g_floor.log); they are not
953 constructed modules.

## Reproduction conventions

Standalone readers use optimized Rust 2021 with checked overflow.
For g_bank split g_char.txt by first coordinate into 0..3,4,5,6,7..11,
named by 0,4,5,6,7; pass each input path separately. Retain stdout as
gb-i.data [hashes](g_bank.data.sha256); index lines start extra, begin,
end or inputs. Pass those five files in order to g_rank, g_pencil
and g_joint. g_lift uses the locked offline release build in slopes36960,
one argument 0,1,2 for the three disjoint slices. Other readers take
no arguments. The audit reconciles receipts and character calculations,
not independent reconstruction of every stencil. No off-shell
representation, vertex spectrum or global action is inferred.
