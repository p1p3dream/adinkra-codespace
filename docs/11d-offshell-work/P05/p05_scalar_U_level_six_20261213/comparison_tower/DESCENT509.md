# A four-slot requirement for high primitive scalars

Under the [ordinary incoming, strict free-deletion assumptions](TEN-GATE.md)
of [BAND497](BAND497.md), the floor increases to

    rank_T C >= 509 · 65536 = 33,357,824.

No grading on C is required. This is a necessary condition on the
discarded free quotient, not on the retained fields. It does not
assert that 509 works. The [withdrawn height argument](HEIGHT-SIX.md)
is not used.

## 1. An invariant necessary condition at any size

Use doubled B5 weights and the fourfold Casimir q of TEN-CASIMIR.
For a nonzero primitive alternating form of type 4224 at length
11, or 1408 at length 13, **some four-slot projection is 1144**,
i.e. weight 44000. Here the r-slot support is the subrepresentation
spanned by all contractions with the other slots, using the full
orbit of the form. It consists of primitive r-forms since traces
commute with contractions. Taking further slots cannot enlarge the
corresponding support of the original tensor.

On any irreducible summand of the r-slot support with Casimir q,
the mean on r-1 slots is 55 + (r-2)q/r by the pair expansion in
[TEN-CASIMIR](TEN-CASIMIR.md). It must be in the convex hull of
the available predecessor Casimirs. A predecessor must also differ
by one in absolute value in **each** doubled coordinate, by the
minuscule spinor tensor rule.

Suppose 44000 is missing. The following tiny calculation uses
[all primitive types at lengths 4 through 6](ten_desc_audit.log).

* Four slots have minimum 168 (instead of 160).
* Five slots cannot have 53111: 55+3·187/5 < 168. Minimum now
  195, achieved only by 33333. Next is 215.
* Six slots cannot have q=200 or 208, since 55+2·208/3 < 195.
  Nor can they have q=216: the unique such type 62220 cannot
  neighbor 33333, and 55+2·216/3 < 215. Minimum now 240.

But the actual six-slot means are 330+30·(195-605)/110 and
330+30·(135-715)/156, both below 240. This proves the requirement.
[Newton recursion](ten_desc.rs) with the multiplicities at 497 and
[subset recursion](ten_desc_audit.rs) omitting **only** 44000 give
the same six-slot lower bound.

Consequently if a scalar functional phi in the image of f0* has
primitive leading form at either of those depths, M contains at
least two 1144s. Indeed its four-letter evaluation on M has a
nonzero 1144 part already on the leading layer. This evaluation
is f0* of the same evaluation on a preimage because f0 commutes
with every letter. A nilpotent equivariant map cannot have nonzero
image on an isotypic component of multiplicity one. This works in
the actual module, even when the filtration jump exceeds two.

## 2. Why 497 needs two such copies

The [inventory](ten_need.log), recovered independently from the
opposite half-spin price table in the [audit](ten_desc_audit.log),
has just one 1144, two scalars, and two each of 165, 330 and 1408.

The invariant word f0 acts nontrivially on the scalars. Apply the
valuation rules of BAND497 to harmonic degrees 0012 | 4455 and
[axis spectrum](ten_axis497.log) plus/minus 8,8,7,6. Suppose the
scalar constant block is zero. The low four determinant has order at
least six. Only the high four can contribute at order two to the
fourth elementary coefficient. Since it has order at least four by
the spectrum, that principal determinant also has order at least
four (every permutation has even order bound and even parity).
Crossing permutations of the full determinant cost at least ten,
by [exhaustive check](ten_497.log). This contradicts order eight.

Choose scalar vectors a,b with f0 a=b at depths l,k respectively,
so k>=l+2. The dual phi of a is f0* of the dual of b. Its leading
l-form on Y is primitive. Recall [PAIR-GATE](PAIR-GATE.md):
primitive scalar depths are 3,5,11,13. Both 165 and 330 occur at
depth l-2. They also occur at k-2. Indeed if k>l+2 the k-form is
primitive for lack of a scalar at k-2. If k=l+2 its symplectic
trace is a nonzero multiple of the l-form, so projecting two other
slots detects both types before tracing. This exhausts both copies.
Thus J² b=0: the remaining exterior-square type is a scalar, with
none deeper than b. On a nine-space avoiding pure charges, M is
exterior-free, so k>=8 as in PAIR-GATE.

If k=l+2 then l>=6, impossible by §1. Suppose k>l+2. Applying two
letters to a gives depth at least k-2 by the same exhausted pair
counts (the scalar part is proportional to b). The 1408 triple slots
of both primitive forms exhaust the two copies at l-3 and k-3.
Therefore three letters applied to a have depth at least k-1 and
cannot have type 1408.

Now J^5 a=0. Otherwise projecting the five-letter output to an
irreducible component gives a nonzero alternating tensor. It is
primitive since its trace factors through J³ b=0. Its three-slot
support must be pure 3520: the only other primitive triple type
is the missing 1408. The mean equation 163=165+6(q-275)/20 has
no integral q. This proves the vanishing, hence l>=5 by exterior
freeness on nine charges.

Only l=5 remains. Neither 1408 is in the head now, so Y=4224
and the later primitive scalar has k=11. Its ten-slot mean forces
17160 and 37752 in JM/J²M by TEN-CASIMIR. By §3 the map
z:Y -> JM/J²M is injective at every smooth pure charge z.
Thus actual z-cycles are in JM. In the ungraded ten-space
splitting of TEN-GATE, every line generator is such a cycle.
The annihilator of five letters has exterior depth at least six
on the free summands and at least five on the nine-letter line
summands, whose generators already lie in JM. This puts a in
J^6 M, contradicting l=5. No claim about cycles in JM/J²M is needed.

## 3. The head injectivity used above

Use the two-plane parabolic at z and the compact stabilizer from
[TEN-SPACE](TEN-SPACE.md). Its positive nilradical kills z. A
nonzero kernel in Y would meet the nilradical invariants, the
top slice. The projections to 17160 and 37752 are forced up to
nonzero factors by multiplicity one. At maximum height four their
sources and targets restrict to

    D8 tensor Harm³(D8) -> 222 + 422       (Spin(7) doubled weights),

where D8 is the eight-spinor and z is nonisotropic. The two targets
are the height-four slices of the indicated types, dimensions 35 and
189. At this maximum height the entire tensor is the product of
the top slices. Each target occurs once. Projection to 35 is contraction
against z, leaving as kernel harmonic cubes on z-perp. Those form an
irreducible 77 under the compact stabilizer, by the sphere argument
in TEN-SPACE.

The other projection detects that 77. Apply the vector bilinear
(s,v) -> ((gamma(a)s,v))_a to the first slot and a cubic index, retaining
the two remaining traceless indices. At s=z this bilinear is an
isomorphism on z-perp by the Clifford relations. Hence the resulting
map is injective on the 77. Its target 7 tensor 35 decomposes as
189 + 35 + 21. Neither smaller summand can receive an irreducible
77. The 189 projection therefore suffices, and by multiplicity one
is the required projection. [Weight fold](ten_six.rs), [first line only](ten_six.log).

Here D8 is the eight-spinor and the map inserts z in the first
slot. No inequality on heights of homology generators is used.

## 4. Remaining sizes below 509

The two independent inventories [direct](ten_band.log) and
[price-based](ten_edge_check.log) leave only 503,506 and two
508s. The first two and second 508 have respectively 2,4,3
scalars against 1,3,2 copies of 165, impossible by PAIR-GATE.
The other 508 has only degrees 2 and 5 on axis singlets. The
spectrum is ±6 from its one 120, by the [package calculation](ten_singlets.log).
Both diagonal entries have order at least two, the off-diagonal
ones at least three, impossible for a determinant of order two.
