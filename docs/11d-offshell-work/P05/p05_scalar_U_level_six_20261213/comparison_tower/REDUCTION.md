# Strict covariant reductions of the linear pure-spinor pair

**Question.** After the incoming gauge maps, can one discard a
nonzero finite free module over the local momentum ring, commuting
with all 32 supercharges, preserving Lorentz covariance, and killing
the actual waves in the discarded quotient? This is the mixed route:
restrict the field module to the kernel and quotient the opposite
side by the lifted dual. See [the lifting criterion](MIXED.md) and
[the other reduction questions](MIXED-RESULTS.md). The ground ring
and representation comparisons in those notes are premises here.

**Answer for the tested operators.** No for all regular coefficient
maps of spinor order at most one into unconstrained theta targets.
No for each of the ten isolated multiplicity-one types at homogeneous
weight two. These statements are local at zero momentum. They do
not decide arbitrary second-order maps, higher operators, or strict
11D irreducibility modulo gauge.

1. [Moving projections](MOVING.md) include all seven nonempty
   constant masks and regular momentum-dependent coefficient maps.
   [PBW reduction](FIRST-ORDER.md) covers simultaneous first-order
   outputs and gives a separate head restriction at arbitrary order.
2. [Inventory](ORDER2.md) uses homogeneous degree one for c and
   two for momentum, allowing the order-zero momentum term in the
   weight-two classification. The incoming quotient forces the
   maps to be contractions after the quartic differential. The
   symbol space has dimension 1178528, not fourteen free parameters:
   it has ten types of multiplicity one and four of multiplicity two.
3. The isolated multiplicity-one decisions are as follows:

| types (dimensions) | obstruction to free image |
|---|---|
| 24960 | [1144 first derivative](ORDER2.md) |
| 45056, 91520, 160160, 137280 | [positive-letter direction test](ORDER2.md) |
| 28512, 5280 | [occupation direction test](ORDER2.md) |
| 3520 | [186 generators in rank 184](GRADE16.md), despite a [constant-rank higher slice](SLICE3520.md) |
| 274560 | [two-flip descent](TWO-FLIPS.md) recovers the nonfree Cartan image; when k=4 the coefficient is 7-1-1=5 |
| 302016 | [nontrivial generic kernel](PENCIL.md) but [twelve required invariant lifts and at most eleven](SCALAR-JET.md) |

The conclusions for these isolated types also cover repeated copies
of a single multiplicity-one map. They do **not** combine by taking
intersections of unrelated kernels. One valid combination rule is
a direct sum: separate pure 1144 and pure Cartan output blocks with
no other rows act on disjoint cubic summands 1408 and 4224, respectively,
so their joint image splits over the base. A nonfree direct summand
prevents freeness there.

**Remaining weight-two work.** The [two anchored rows per double
type](double.log) are coordinates for 1408, 10240, 4224 and 36960.
A subspace of a two-copy multiplicity space can be a line or the
whole plane. [Eleven exceptional 4224 lines](RESONANCE.md) fail on
the first transverse slice. Injectivity on that slice for other
lines is not a certificate at the origin for the full map. Neither
all mixtures across intermediates nor general simultaneous outputs
are classified.

No change to the standalone-117 matched-image defect 329273,
ordinary origin comparison dimension 583, or 256 nonzero-null
wave states. The ordinary +2 and raw -4 first normal conventions
remain distinct. No strict off-shell construction or global action
follows from these exclusions.

## Receipt check without redoing eliminations

From this directory run sh check-reduction.sh. The manifests bind
the Rust readers, actual logs, integer row banks and the cited
local lineage. Digests check identity, not mathematical correctness.
