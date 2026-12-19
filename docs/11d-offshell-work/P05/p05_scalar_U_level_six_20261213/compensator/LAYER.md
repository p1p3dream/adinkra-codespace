# First radical layer: 51 more inventory exclusions

In the [homogeneous saturated free-kernel problem](KERNEL.md), not
the ordinary gauge problem, only two of the 53 vectors of right width
seven survive this test. Along with the [width-eight screen](PARITY.md)
there are now **55** undecided vectors: 16,36,2,1 at widths 5,6,7,8.
These are necessary screens only. There is no new physical probe.

## Why a one-letter test suffices at seven

Normalize at the generic rest point as in [the active test](ACTIVE.md).
Let T be the annihilator of the retained right row space, in the massive
simple S. Every element of the proposed submodule kills T. At right
width seven an extremal free generator has weights ±15. Its homogeneous
degree e must have 0 ≤ e-15 and e+15 ≤ 32. Since combined weights are
even, some nonzero vector at the null point has combined weight 0 or 2.
Saturation and freeness away from the vertex are needed for this test.

Lift homogeneously for this torus and restrict to the two-plane where
the active square is fixed and transverse momenta vanish. The other
null coordinate has combined weight four, so it cannot enter. The
transverse momenta of weight two vanish throughout the plane. By PBW,
a nonzero weight-two vector there has the form sum b_i(a) r_i, with a
the active half and r the other half. Its coefficients at the normalized
rest point are the same. A weight-zero vector b(a) also yields a
nonzero one-letter vector by **left** multiplication by a single r_i;
PBW independence and invertibility at the rest point suffice.

Identify S with the Clifford algebra of the transverse 16-plane, i.e.
End(A), A of dimension 256. Use Hermitian Clifford letters c_i with
square one. On S the first half acts by left multiplication and the
second by right multiplication times the Clifford parity and a common
phase i. This gives the correct commuting squares and anticommutation.
The isotropic combinations act by exterior multiplication and contraction.
All tests below use even exterior degrees, so the common phase and
parity introduce no relative signs. On one output row of the b_i the
necessary equation is

    sum_i u_i M c_i = 0 for every M in T,   u_i in A*.

Thus full column rank **4096** rules out both low weights. Ranks are
lower bounds over characteristic zero from unit reductions. No inference
uses the converse. The 4096 is not a count of fields or physical states.

## Handling an arbitrary missing line

Every width-seven inventory misses the whole Spin(10) 660 in degree
eight. A missing 770 or 120 need not be homogeneous in Fock degree:
the two copies are in 4,12 or 2,14 respectively. Let M(v) denote the
lower copy, P the chirality operator on A. Left multiplication by P
flips the first 16-plane and fixes the second. In Spin(10) this induces
the outer automorphism fixing transverse Spin(9) and reversing the
generators mixing the distinguished axis with the other nine. It
interchanges creation and annihilation up to sign and sends degree j
to 16-j. Equivalently on End(A) this is Clifford volume multiplication.
Let s act by the distinguished reflection on the tensor model of the
770 (traceless curvature) or 120 (three-form). Then P M(s v) is an
intertwiner into the opposite copy. By multiplicity one per degree,
a missing copy has the form

    alpha M(v) + beta P M(s v),   (alpha,beta) nonzero.

The 770 branches as 44+495 (even number of distinguished indices)
and 231 (odd). The 120 gives 84 and 36. On one transverse summand
write s v = epsilon v. Split the **unknown rows** according to
u_i P = eta u_i. Their outputs have opposite parity -eta and cannot
cancel across eta. For each eta the multiplier is alpha + epsilon eta beta.
At least one of the two reflection sectors is therefore effective,
including at exceptional ratios. Test each sector separately together
with 660. The 1050 test concerns a completely missing conjugate package
in degree four, not a moving line. That test is redundant in the final
disjoint count.

## Computation and controls

[layer.rs](layer.rs) uses the signed Clifford frame and its invariant
eight-form from [nucleus.inc](../minimal_tower/edge641/nucleus.inc).
On exterior powers use C9 = -sum_(i<j) act(g_i g_j)^2, four times
the vector-normalized Casimir. The eigenvalues at degree two are 56
and 72, at degree four 72,96,128,80,120 in order 44,231,495,126,924.
Products of C9 minus the unwanted eigenvalues suffice without division.
The invariant eight-form lies in the 660, the only degree-eight
Spin(10) type with a transverse singlet. Its one- and two-step images
by act(g_i) stay there: the mixing generators are proportional to
i g_i. Thus every equation used belongs to the required space.
The first implementation strips a constant power of i from each
input and absorbs the second octet's phase into its unknowns. It
checks parity uniformity, support of every row in one block, and
the known middle-degree relation sum c_i M c_i=0.

[layer_audit.rs](layer_audit.rs) uses a second prime, actual i=256
modulo 65537, reversed Clifford ordering, a two-letter formula for
the squared rotation, different masks and opposite pivot order. The
660 subset is obtained independently by transverse spectral filtering.
Its Spin(9) eigenvalues are 0,32,72,120,176; the 4125 gives 128,144,168;
the 8085 gives 72,80,112,120,160,168. The filter **drops** collisions,
retaining only 0,32,176. In the 84 test the subset is rotated within
the 660. The logged audit rows are extracted from the corresponding
separate invocations; the source groups those plans. Earlier exploratory
Spin(10) quadratic filtering at degree eight was invalid: all three
types have the same doubled Casimir 192. No such filtering is used
for the results here.

[First runs](layer.log) and [audit](layer_audit.log) give 16 blocks of
rank 256 for every required alternative at 65521 and 65537.
[Disjoint count](narrow.rs) starts from the one-sided list, applies
the width test and checks each log. Missing 770 removes 49, then
missing 120 removes two. The [remaining two](narrow.log) omit only
the 660, or that and a line of singlets. The 660 by itself cannot
give full column rank: u_i = u c_i always works on exterior degree
eight. A generic missing singlet line cannot be replaced by a chosen
degree-zero input.
