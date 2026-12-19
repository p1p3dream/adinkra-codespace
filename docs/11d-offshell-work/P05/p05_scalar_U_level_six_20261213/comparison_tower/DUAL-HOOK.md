# A two-letter obstruction at height 14

In the characteristic-zero strict, free quotient problem of
[FREE-DELETION](FREE-DELETION.md), the whole vertex top at
doubled height 14 cannot consist of any multiplicities of
G0,G1,G2,G3 with G2 present. Here Gj is the j-form on the transverse
nine-vector and S is the transverse spinor of dimension 16.
This excludes the 56223 character, without assuming that separate
first-return paths vanish. The argument uses the opposite null
ray of the **same** free germ, not just longitudinal data for X.

## 1. Select an aligned pair, not a diagonal return entry

Use [SEVEN-LEVI](SEVEN-LEVI.md), with layers Wj at height 14-j,
X lowering and Y raising at zero momentum. Write D=Y^t on the
indexed dual. Dual top functionals pull back injectively to
length 11, with only positive slots and with height-3 heads
3111 or 3333. A D letter deletes a positive slot with its exterior
sign. In particular every element of R=D(S)W0* has only a
length-10 reading, and this reading is injective on R. This uses
joint injectivity of all word pullbacks, not a word grading.

Only G3 feeds V3=3331. A transpose functional on that forward
channel is pure G3. Its F3 reading is confined to the 3111 line
satisfying occupied V0, by [the pure tests](EIGHT-SUPPORT.md).
Extend by zero on all other species: this lies in D0 (the dual
kernel at V0), by injectivity of the reading. The nonzero V0-V1
transfer on G3 puts it in U1, impossible by the pure F1 test.
Thus X3=0. This holds for the entire multiplicity space.

Apply [RETURN02](RETURN02.md) with the extra degree 3 and the
diagonal iteration of [FREE-54860](FREE-54860.md). Allow all
four types, support 15. At 3111 the [iteration](ten_form14_short.log#L11)
leaves nothing; this is also necessary for any subset. At 3333
use just the first, unrestricted target-2 system. For a chosen
nonzero G2 target functional, decompose its composite H X on
S tensor Gj into the incidence maps indexed by r. Each coefficient
is a linear functional on the source multiplicity, **the same
for every head copy**. Evaluating the source tensors against
it gives the unknown highest tensor for (j,r). The diagonal
binomial sum for j=2 is the chosen target functional, by the
polarized square.

The [matrix](ten_full_pivots.rs) has 21 columns and rank at least
20 even before restricting the sources. Its selected integral
rows were eliminated over the rationals. In its zero-based highest
basis b0,...,b7, of form degrees (3,2,3,0,2,1,3,3), the
[remaining line](ten_full_pivots.log) is

    f2 = 2 b1 + b4,       f3 = 6 b2 + b6 - b7,
    j=0: (36 b3),         j=1: (0,0),
    j=2: (0,6 f2,12 f2),  j=3: (0,f3,-2 f3).

The displayed coefficients satisfy the unrestricted system as
well: the restricted null line lies in the unrestricted kernel,
whose dimension is at most one. They are tensor coordinates
in the incidence basis, not separate return entries. The diagonal
sum on G2 is 24 f2. Thus at least one head copy has nonzero
scale, or the chosen target would read zero everywhere.

Take the source functional at r=1 divided by 6 on G2, and the
one at r=1 on G3. They define nonzero equivariant maps from the
two dual form spaces into W0*. Together denote them by T.
On every 3333 head copy T has reading (f2,f3) times a common
scalar. We have selected T **before** applying any two-letter
relations. Taking words on its values acts on the charge slots
and carries the multiplicity coefficients unchanged. No independent
scalings of the two readings per head are permitted. Other top
copies are not among the arguments of these tests.

## 2. Second contractions

Work in the exterior-mask convention of [the reader](ten_hook_orbit562.rs).
Form axes 0..3 and 4..7 are paired with metric 1/2, and axis 8
has norm one. B_A(x,y) is the spinor pairing with the unnormalized
alternating gamma product on the ordered axes A, of length 2 or
3. A tensor component f is an ordered form monomial. Delete
two occupied letters x>y in that order, multiplying the two
exterior signs. The separate invariant contractions B_f on the
two form degrees vanish identically on the highest tensor
[over the integers](ten_second_scalar.log), hence on its orbit.

For three more tests take a,b,c = 0,1,2. In each row remove
the metric mates of the indicated axes from f by successive
interior products, then pair the deleted letters using B on the
displayed prefix followed by the remaining axes of f. Use
coordinate removal (no factor 1/2). A missing mate gives zero.

    weight   G2 remove / prefix   G3 remove / prefix   G3 read / G2 read
    4000        a   / a               a   / a                  18
    4400        ab  / ab              ab  / ab                -90
    4420        ab  / abc             abc / ab                 -4

The ratio means the linear identity read3 = r read2, including
zero rows. The [orbit certificate](ten_hook_orbit562.log) takes
actual integral lowering words from the aligned highest vector.
672 independent words modulo 1000000007 exhaust the 3333 irrep
by dimension. On those same words **all** identities are checked
over the integers, with 13265, 3967 and 2476 nonzero row pairs.
The three checks therefore hold on every head vector. Injectivity
of word pullback turns them into literal relations on D^2 T.
They also hold on every rotation of the probes by equivariance.
There is no inference of vanishing from modular zero alone.

## 3. The Clifford symbol is forced

Use a boost- and Spin(9)-equivariant frame on the opposite
longitudinal ray as in [LONGITUDINAL44](LONGITUDINAL44.md),
now on the indexed dual. Write Q(a)^2=s(a,a), Q(0 momentum)=D.
The coefficient of s^j shifts indexed height by -1+2j.
On T, Q is exactly D; alternating Q^2 differs from alternating
D^2 only by s times a term in W0*. None of the three table
weights (or their negatives) is a weight of the form top, since
each has a coordinate of absolute value 4. Thus all three
relations lift unchanged. The two scalar reads may have a linear
term, which we retain.

After adjoining sqrt(s) and inverting s put Gamma=Q/sqrt(s).
Work on one 256-dimensional Clifford simple at a time, projecting
the values of T onto it. On the resulting space of 256 times
(36+84) coefficients impose only the three table relations and
their rotations, with alternating Gamma pairs replacing exterior
deletion. The solution space is invariant under the spin lift
on the Clifford simple together with rotation on the forms,
independently of any transverse action on multiplicities.

Here is the exact identification of that space. Identify Alt2 S
with G2+G3 by the map B2 plus twice B3, raising the form indices
by the inverse metric. Both are nonzero intertwiners and the
two summands occur once. In the resulting spinor coordinates the
solutions are precisely

    T_ab = Gamma_a z_b - Gamma_b z_a.                         (1)

In these coordinates T is viewed as a tensor with one Clifford
value per antisymmetric pair; equivalently apply the displayed
form isomorphism to the right hand side to get the original T.

* Upper bound: [highest-weight test](ten_ray_dual562.rs),
  [output](ten_ray_dual562.log), [reverse ordering and Weyl sum](ten_ray_weyl562.rs),
  [output](ten_ray_weyl562.log). In the eight-mode Clifford
  realization use creators on masks 8..15, signed annihilators
  on the paired masks, vacuum weight (0,0,0,-4). A common
  normalization of all generators cancels in these homogeneous
  tests. All 16384 generator commutators with the four simple
  raises are checked. At every dominant weight impose the four
  raises and the table rows on signed unpaired coordinate axes.
  These rows are necessary, not assumed sufficient for all
  rotations. Modular ranks give upper bounds on highest
  multiplicities. The Weyl sums before and after are 30720 and
  **4096** at most after the tests.
* Containment: [symbol evaluation](ten_sigma_exact562.rs),
  [log](ten_sigma_exact562.log). For each of the 256 times 16
  elementary z, apply the three tests on (0,1,2) to the right
  hand side. The two contributions before doubling B3 start
  (-864,432), (-2880,1440), (384,-192); in every output row
  the first plus twice the second vanishes over the integers.
  Equivariance gives all rotations. The scalar tests are **not**
  imposed in this dimension comparison.
* In an orthonormal frame put c=sum Gamma^a z_a. Contracting
  (1) gives sum Gamma^a T_ab = 14 z_b + Gamma_b c and then
  sum Gamma^b Gamma^a T_ab = 30 c. Thus (1) is injective in z.
  Its 4096-dimensional image exhausts the upper bound.

## 4. Return to the lattice

With repeated indices contracted, put

    h = Q^b Q^a T_ab / (30s),
    w_b = (Q^a T_ab - Q_b h)/14.

The double contraction is invariant, hence a combination of
the two scalar tests in section 2. Its constant term vanishes.
The only other possible term is s times a top scalar. Thus h
is a constant in W0*, not an arbitrary vector in W1*. Since
Q on the top has no higher terms, w is constant and lies in R.
The inverse formulas give, first on the punctured ray and then
by freeness on the germ,

    s T_ab = Q_a w_b - Q_b w_a.

At zero D_a w_b is symmetric in a,b. Then D_c D_a w_b is
alternating in c,a and symmetric in a,b. The braid relation
for these two transpositions gives the negative of the same
tensor, so it vanishes. Every length-10 positive reading of w
therefore vanishes. Injectivity on R gives w=0, and now sT=0,
contradicting the nonzero aligned top. This proves the assertion.
