# A ten-charge restriction at every derivative order

Take a **nonzero graded strict T-free quotient** of the ordinary
incoming module N, with Spin(11) covariance and the grading of
[WEIGHT-TWO](WEIGHT-TWO.md). Use the same characteristic-zero
comparison hypotheses. No kinetic form and no bound on the PBW
weight are needed. Write M for the fibre of this quotient at the
momentum origin, graded by length j = 32 minus theta degree.
The vertex charges raise length by one. M is generated in length
zero since the top theta form generates the cover. Its length-zero
space Y is a nonzero quotient of Gamma_3, hence 1408, 4224 or both.
Write c = dim Y.

**Result.** On Y every charge corresponding to a smooth projective
pure spinor is injective. For a general ten-space W of charges the map

    exterior(W) tensor Y -> M,     a tensor y -> a y

is injective. In particular the field count is at least 1024 c and
no simultaneous charge socle can have theta degree above 22. By
WEIGHT-TWO, the **largest** socle degree therefore lies in [3,22].
With just the 4224 head, theta degree 22 cannot be the *smallest*
socle degree either. These are necessary conditions, not existence.

## A finite section in charge space

Let X in projective 31-space be the eleven-quadric variety of charge
lines beta(z,z)=0, not the momentum light cone. By the [resolution
premise](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md)
and [orbit calculation](ORBIT-CUT.md), the affine coordinate ring is
Cohen-Macaulay of dimension 23 with numerator over (1-t)^23

    1 + 9t + 34t² + 66t³ + 66t⁴ + 34t⁵ + 9t⁶ + t⁷.

Hence a general 10-dimensional W cuts X in 220 reduced smooth points
z_i, avoiding the smaller orbit. Indeed its 22 linear equations form
a regular sequence. The smaller projective orbit has dimension 15.
For fixed smooth z the W containing z have codimension 22 and failure
of transversality imposes a further proper determinantal condition.
The section ring has depth one, so is saturated. The evaluation
ranks in degrees zero through seven are exactly

    1, 10, 44, 110, 176, 210, 219, 220.

In particular one cannot interpolate independent nonzero vector
values at all 220 points by homogeneous forms of degree at most six.
Representatives of lines can be scaled arbitrarily.

## The kernels must be independent

Away from X, Q_z on M is acyclic by differentiating its square in a
momentum variable with nonzero coefficient. This uses T-freeness.
At z_i the nine independent transverse charges on H_i=H(M,Q_zi)
are exterior creators with derivative partners: the polar map
W/k z_i -> V has rank nine by transversality. Differentiate the
bracket once for mixed anticommutators and the square twice for
the derivative pairs on homology, as in [PURE-CHARGE](PURE-CHARGE.md).
Thus H_i is free over exterior(W/k z_i) by the nine creation and
annihilation relations. In particular the product of nine transverse
charges is injective on its length-zero part, ker(Q_zi on Y).

If a sum of vectors y_i from these kernels is zero, apply such a
product for i **modulo im Q_zi**. On y_j for j different from i
choose a transverse basis containing z_j. This change is legal even
on noncycles: modulo that image any product is independent of lifts
of the nine arguments and changes only by the determinant of a basis
change, by exterior anticommutation. So every other term vanishes.
The survivor forces y_i=0. All 220 subspaces are independent. Their
common dimension, by transitivity on the smooth orbit, is at most
floor(5632/220) = 25.

## Why even one head cycle is impossible

At the standard smooth point z=empty + first triple use the height
and stabilizer of [NEUTRAL](NEUTRAL.md). Let L be its two-dimensional
Clifford annihilator in the vector representation. The plane
parabolic has Levi with semisimple part Spin(7) times SL(2).
The top spinor slice D, killed by L, is the eight-dimensional spinor
of Spin(7), at height 1. The positive nilradical fixes z.

A nonzero head kernel is stable under that nilradical, so has a
nonzero vector killed by it. In either irreducible head type those
joint invariants are precisely the top slice, at height 3. Indeed
the invariant space is Levi stable; each Levi highest vector in it
is highest for the whole group. The two slices are respectively
the eight and the traceless symmetric cube of D (dimension 112)
by the highest weights 33111 and 33333. Equivalently the full slice
is Sym³ D: vector quadrics times one spinor reach only height two.

The Spin(7) metric on D has (z,z) nonzero, and D = k z + U as
stabilizer modules, where the seven U is obtained by Clifford
multiplication by the transverse seven-space on z. In Sym³ D the
possible small constituents are exactly two singlets and two sevens;
the others have dimensions 27 and 77. Here is a way to see
irreducibility without assuming a branching table. Use the compact
stabilizer from NEUTRAL on the real transverse seven-space. Its SU(3)
fixes the parity axis and acts transitively on the perpendicular unit
five-sphere. The extra generator R moves the axis since its
commutator with parity is nonzero. Hence the orbit of the axis has
full tangent space and, by compactness, is the whole six-sphere.
In each harmonic degree the SU(3)-fixed space has dimension at most
one: an invariant polynomial uses just the axis and squared
perpendicular radius, with coefficients fixed recursively by the
Laplacian. Every nonzero invariant summand has a nonzero evaluation
at the axis after rotation, hence has an SU(3)-fixed vector by
averaging. This proves irreducibility of the harmonics. Apply this
through degree three to Sym³(1+U).

Consequently a nonzero kernel contains a singlet or a seven in
the top slice. Both admit **polynomial** representatives on the
smooth orbit, including arbitrary mixtures of the two copies.
Let the two projections be the fixed Spin(11) projections of Sym³ S
onto the head types, omitting unavailable types. On the top slice
they are trace and harmonic projection. Use respectively

    z³,                        degree 3,
    z² gamma(beta(z,a)) z,     degree 4, for a constant spinor a.

The polar image is L-perp by adjointness and rank nine. Thus the
last factor in the second formula spans U. Both projections are
nonzero on each family: the traces are multiples of z or of the
perpendicular vector, and neither cubic is divisible by the
nondegenerate metric as a polynomial. This also explains why fixed
linear combinations realize every line of multiplicities. By
covariance the chosen combination takes values in the head kernels
on the entire smooth orbit, and one can choose a common a avoiding
the finitely many vanishing subspaces. This contradicts the section
evaluation ranks and independence. [Spin control](ten_control.rs)
checks the polar map, trace, harmonic and axis conditions including
the isotropic negative control [log](ten_control.log).

## The ten-space splitting

Put E = exterior(W), E_i = E/(z_i). For each i lift homogeneous free
E_i generators of H_i to cycles. They define a map from copies of
E_i into M, inducing an isomorphism on z_i homology. It has a graded
left inverse: dualize over the ground field, lift dual generators
on homology to cycles in the dual module, and dualize back.
Indeed the dual of E_i is free up to the volume shift, and zero
differential on the source E_i means the composite is literally
identity if it is identity on homology. For the simultaneous map,
cross composites land in the radical since z_i acts by a nonzero
letter on every other E_j. Thus the total composite is invertible
by graded Nakayama. The complement has vanishing homology for every
nonzero W charge (the other summands are acyclic off their own lines).
It is E-free by the exterior-algebra test of PURE-CHARGE §2.

All E_i generators start in length at least one by head injectivity.
So Y generates free E summands. Every W-socle has length at least
ten, since E has length ten and E_i length nine. More precisely,

    Hilb(M;t) = (1+t)^10 g(t) + 220 (1+t)^9 h(t),

with nonnegative integral coefficients, g(0)=c, h(0)=0. Here h
counts homogeneous E_i generators, independent of i since the
homology Hilbert series is constant on the orbit. No claim is made
that the splitting respects all 32 charges or rotations.

If M ends in length ten, g=c and h=m t. Then length one has
dimension 10c+220m and total dimension 1024c+512·220m is divisible
by 65536 by the non-null Clifford algebra. Length one is a quotient
of S tensor Y. [Signed Weyl enumeration](head_ten.rs) checks the
resolution numerator and all subcharacters by dimension alone
[log](head_ten.log). For Y=4224 none pass; the other two heads have
arithmetic survivors. No gauge or angle tests were imposed on these
survivors. The longest nonzero length is a socle length, which gives
the stated bound for 4224. This does not bound ungraded deformations.
