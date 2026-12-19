# The wave is the count-three invariant in the radical socle

This gives a finite wave test for an **actual** strict map in
[MIXED](MIXED.md), at any quotient size. Use the ordinary comparison
premises of [OPPOSITE](OPPOSITE.md). No ghost differential on the
discarded quotient C is assumed. In particular, exactness of a
matrix factorization on some source sector would not imply this test.

## Socle after incoming gauge

At nonzero null momentum take the active Cl16 charges Q, the radical
charges Y and j = radical lambda degree plus radical theta degree
as in [GD-WAVE](GD-WAVE.md). Normalize Q(a)^2 = s (a,a) on the
ray. Over a splitting field write F for the active Clifford simple,
with transverse restriction 44+84+Z, Z=128. The radical socle is
the common kernel of the sixteen Y. It is an active submodule.
For a free theta term the socle consists exactly of the vectors
with **no radical theta**. The active theta space is regular:
ordered active charges on the filled active theta form give a
triangular basis by the leading contractions.

The positive incoming resolution splits over the charge algebra
at this fibre, by the [height-one splitting](NULL-ORDER.md#upper-bound-a-noncanonical-local-splitting-after-scaling)
and reduction to the residue field. Equivalently, off the origin
the T-free resolution terms and locally free incoming cokernel
give a resolution on the fibre. The finite Clifford algebra there
is Frobenius (pair complementary PBW monomials by the volume
coefficient), hence successive projective injections split from
the left. Thus taking the radical socle is exact on this resolution.
No choice of splitting preserving rotations or j is needed: the
differentials themselves preserve j, so the exact socle sequence
can be read component by component.

On the socle at j=3 there is no quadratic source. The entire cubic
piece consequently injects into N and equals this component of its
socle. It is the regular active module times the all-radical cubic

    Sym^3 S / (norm squared times S) = Z + B,   B=3333.

Here S is the transverse 16. The two cubic constituents are as
in [VOLUME19](VOLUME19.md), now at the opposite extreme. Removing
the left active simple, the multiplicity is F* tensor (Z+B), with
**one** Spin(9) invariant through Z.

## Why this copy is closed

The outgoing differential sends this space into the quartic socle at
j=3. It acts on radical-theta-free inputs only through active lambda.
The quartic coefficient with three radical and one active lambda is

    S tensor (Z+B) modulo the mixed vector relations.

Before the mixed relations the only overlaps with F are one 44 and
one 84, both from S tensor Z, by the minuscule rule. Both are removed.
Indeed use real symmetric transverse gammas g_i squaring to 1. The
mixed vector quadrics are the pairings of the active variable with
g_i x for radical spinor x. Multiply these by traceless radical
quadratics q_i in V+G4. A kernel vector has

    sum_i g_i x q_i(x) = (x,x) A x

for a constant matrix A, accounting for the radical trace. The
domain V tensor (V+G4) contains the 44 and 84 once each. On 44
there is no A since End S has only the forms. Pairing with g_j x
then gives q_j=0. On 84 a nonzero kernel would give a whole copy
of three-blades as A by the same injectivity and equivariance.
Take A=g_a g_b g_c for three distinct orthonormal axes. For real
unit x the vectors g_i x are orthonormal. The equation implies

    sum_i (x^t g_i A x)^2 = 1.

Three terms vanish by skewness. Each of the other six involves a
symmetric traceless four-blade squaring to 1. Its mean square on
the sphere is 2/18 by the fourth moment (the sum of the three
metric pairings divided by 16 times 18). The average is 2/3, not 1.
Thus the 84 also maps nontrivially. This argument over the real
model proves the complex assertion as well.

There is therefore no compact invariant in the quartic multiplicity
at this socle count. The cubic invariant simple is killed by the
outgoing differential. It already has dimension 256, the entire
ordinary [nonzero-null kernel after gauge](../../p05_full32_pure_spinor_full_first_normal_transport-20261203.md).
This identifies the wave, not just a dimension match. In contrast,
the j=0 source of the maximal top has zero wave kernel, by VOLUME19.

## One polynomial representative tests the whole wave

Let pi:N -> C be the actual equivariant strict free quotient map.
Use the charge signs of the cubic term. Let h_i be filled theta
times a radical Z cubic corresponding to z_i, for an orthonormal
basis of the Z summand of F in compact conventions. Use one fixed
equivariant identification on this summand. Omega_Y is the ordered
volume of a basis of the radical letters. Up to one common nonzero
factor, Omega_Y h_i corresponds to the unit of the regular active
algebra times z_i. Fix any nonzero v in the 44 of F. In a unit-label
Clifford model expand the rank-one matrix

    v z_i^* = sum_I a_(i,I) Gamma_I .

The monomials are ordered products on distinct orthonormal labels,
forming a basis of End F. Only odd lengths 1 through 15 occur,
because the two summands have opposite chirality. Test the vector

    w_pi(v) = sum_(i,I) a_(i,I) s^((15-|I|)/2) Q_I Omega_Y pi(h_i).

Over the Laurent splitting field this is s^(15/2) times the image
of v tensor the invariant sum of z_i^* tensor z_i in the multiplicity.
No square roots remain in the displayed test. The invariant is
independent of orthonormal basis. A change of identification or
volume normalization only changes a common nonzero factor. A single
nonzero v suffices by simplicity, even if the target has many
copies: the multiplicity image is a **vector**, not necessarily one
scalar. The test is zero iff pi kills the ordinary wave. It applies
at the generic null prime by the orbit and faithful extension
argument in GD-WAVE, not by sampling an arbitrary matrix entry.

## Exact jet bounds in the covariant free frame

Use an equivariant frame as in [LONGITUDINAL44](LONGITUDINAL44.md).
The maximum doubled height is at most 19: the head reaches at most
three and at most sixteen raising letters can occur. A coefficient
of order l on the ray adds 2l to the nominal height change. Since
h_i is at -3, a term of pi(h_i) of order greater than three is
killed by Omega_Y: even the constant volume raises by 16. Thus
**only orders 0 through 3 of pi on those generators are needed**,
not just an asymptotic approximation. Charge coefficients still
have to be included.

At total order r the displayed test has height -2+2r. Indeed the
volume contributes 16, the active word contributes -|I|, and its
explicit prefactor uses (15-|I|)/2 orders. Each coefficient is of
transverse type 44 and killed by all positive off-Levi raises. To
see the latter, the null rotations preserve the wave; they commute
with the active charges there, since their commutators are radical
charges. They consequently act by scalars on one Clifford simple,
and the nine-vector has no invariant linear functional. In a
constant equivariant frame this holds coefficient by coefficient.
A primitive 44 requires doubled height at least 4 by dominance
of the Spin(11) highest weight. The exact test hence has only

    r = 3,4,5,6,7,8,9,10    (heights 4,6,...,18).

A nonzero coefficient disqualifies this map for MIXED; all zero
passes the wave condition for this map only. Neither a map nor a
proof about **all** maps is supplied here. In particular a quotient
need not preserve the radical count. The existence of the
count-zero block [RAY19](RAY19.md) does not decide this test.

## Size of the possible ambiguity

The [character check](ten_wave3_socle.rs) gives the compact trivial
multiplicities in the radical socle, after removing the active
simple, at j=0,1,2,3 respectively:

    1, 0, 1, 1.

Take the alternating sum of the four socles by exactness. For each
lambda degree through three, split the spinors into two halves and
subtract the quadratic relations by radical count (scalar, vector,
scalar at 0,1,2). There are no cubic syzygies by the [resolution
premise](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md).
The [log](ten_wave3_socle.log) lists the overlaps with the three F
types and checks the two input overlaps in the quartic argument.
The invariant at count one in the cubic cancels against the 84 in
the quadratic. Count two need not be identified with either extreme.

The socle of N is Omega_Y N by projectivity at this point. Thus
for a surjection the dimension of the compact invariant multiplicity
in **Omega_Y C** is at most three, not necessarily one. This need
not be the entire radical socle of C. A count-j generator has height
3-2j before applying the volume; every correction adds nonnegative
height, so it contributes zero if the maximum height is below
19-2j. In particular the invariant bound drops to two below 19,
one below 15, zero below 13. For the actual range of source
coordinate changes, see [STABLE-END](STABLE-END.md).
