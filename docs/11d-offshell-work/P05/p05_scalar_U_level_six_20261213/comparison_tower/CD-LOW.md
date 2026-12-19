# Full 4224 plane with additional equations

Under [MIXED](MIXED.md), in the homogeneous weight-two inventory of
[ORDER2](ORDER2.md), no list containing both 4224 anchors has
momentum-free discarded image. Work at the ordinary origin over
characteristic zero. This is a conditional test on a kernel fibre,
not a classification of strict multiplets.

Write C,D as in [Cartan coordinates](CARTAN-COORDINATES.md).
The plane alone is [PLANE4224](PLANE4224.md).
An added 36960 row is covered by [JOINT-PENCILS](JOINT-PENCILS.md)
(use D), [ENDPOINTS](ENDPOINTS.md) (use C+D for x=0), or the
G-detector case. The 274560, 137280 and 302016 cases are already
covered by the G-detector argument ending in [GD-HOOK](GD-HOOK.md),
[CARTAN-THREE](CARTAN-THREE.md) and the J classification ending in
[JFINITE](JFINITE.md). Here are the remaining additions.

## Whole-kernel restriction

Use [cd_select.rs](cd_select.rs) on plane4224.log. At each of 166
doubled D5 positions up to last sign, let n be the raw highest-space
dimension, m the gauge-subtracted multiplicity in Y, r the modular
plane rank and k=m-r. Keep the 79 positive k [rows](cd_select.txt).

[cd_bank.rs](cd_bank.rs) retains **all** n-r free coordinates of
the modular plane kernel, not an assumed complement of dimension k.
The string kernel basis has a distinct identity coordinate per free
variable. The second kernel basis has the same property in that basis.
Their composite is injective (read the nested free coordinates) and
spans the whole modular solution. Thus the rank gain of any extra
stack is the rank of its restriction to this basis. Use the raw
stack for specialization, not base change of the characteristic-zero
kernel. Full string dimensions match the character, so the raw bases
lift at the prime. Rank gain k suffices: the incoming gauge has
already been subtracted once in m. No separate lift of a modular
plane vector is assumed.

Use both ordered 4224 anchors at all four lowest probes, and the
[G-LOW](G-LOW.md) word dictionary and signs for additional rows.
For each pencil use matching probe words on both halves. Modular
row reduction of the horizontal pair preserves all specializations
over the residue field. The [bank receipt](cd_bank.log) covers
36238 string variables and 3587 highest columns. Save the full
stream as cd.data [digest](cd-bank.sha256).

## Support, not additive rank

[g_rank.rs](g_rank.rs) reads this stream. [cd_check](cd_check.log)
checks the [bounds](cd_rank.log) against the source dimensions:
5280, 28512, 45056, 91520, 160160, 24960, 3520 and both endpoints
of each of 1408 and 10240 all give empty or strictly separated
supports. The prices are nonnegative sums of B5 multiplicities
outside the Tor correction, verified by folding and inversion.
Every possible nonzero X costs strictly negatively, regardless of
the remaining multiplicities. X=0 would contradict positive Tor
and torsion-freeness as in [JOINT-ANCHORS](JOINT-ANCHORS.md).
These exclusions persist after adding equations.

For a finite reduction U+tV, [cd_pencils](cd_pencils.rs) interpolates
selected k-minors, checking an extra evaluation. If any is nonzero
at a residue, the position is absent. Use a single projective
specialization for all deficient positions, including algebraic
extensions, as in [MIXED-LOW](MIXED-LOW.md); infinity uses V above.
[cd_groups](cd_groups.rs) takes squarefree common factors and
separates their supports. [Independent check](cd_transfer.rs)
reconciles 496 logged polynomials, 158 gcds and their squarefree
products against [the groups](cd_groups.log). No common root survives
for 10240. Of 16 coprime pieces for 1408, 15 are strictly separated.
The exception t-63 has the same 31 positions as final_low.log.

## The residue 63

Since C factors through G, ker(G,D) is contained in ker(C,D).
[GD-EXACT](GD-EXACT.md) gives the dimension on the left. Where the
modular upper bound on the right agrees, the two subspaces are equal
in characteristic zero. The [join](cd_transfer.log) checks all
positions. The only unequal bounds are 22220, 42200, 42222, 44220,
44400, 64200 and 86200 (one digit per doubled coordinate).
Only the first two are in the 31, and neither is a positive term
of the literal test.

* Off literal 63, all six exact removals 22200, 31111, 42000,
  42220, 53111 and 62200 are on equal subspaces. The pencil
  restrictions are consequently identical, up to basis, to the
  ones in MIXED-LOW section 3. Its exact pure constraints and
  final division by t-63 apply unchanged, not by dividing a
  zero residue. The other 25 have price at most -1, including
  the two exceptions that occur. This part is monotone.
* At literal 63 the B5 (8,6,6,4,0) formula in section 4 has
  positives 73111 and 82200, each at most one by equality there.
  The two lower multiplicities at (10,2,2,0,0) and (11,3,1,1,1)
  are at least 2 and 1 by inclusion from the exact G,D,H(63)
  computation. Thus the multiplicity is at most -1. This step
  is not monotone. Any further independent low row instead
  invokes a preceding strict separator (two 1408 lines contain
  V); other additions were handled above.

Reproduction: Rust 2021, optimized with overflow checks. Use
cd_select > cd_select.txt, cd_bank cd_select.txt > cd.data,
g_rank cd.data, cd_check, cd_pencils cd.data, cd_groups, cd_transfer,
saving each reader's stdout under its corresponding log name as in
the manifest (cd_bank.log retains begin/end/inputs). No wave read,
no change to the 256 nonzero-null, 583 ordinary-origin or 329273
matched-defect scopes.
