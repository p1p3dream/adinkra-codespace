# The first infinitesimal Cartan cut: a generic Clifford test

**Claim under the same coefficient-ring and comparison premises.**
Let Γ be the eleven-quadric ring. Take any nonempty invariant
projective subscheme, including a thickening, and use its homogeneous
coordinate ring B=Γ/J (saturated homogeneous ideal). Consider the
strict map from N to the image of D_3 on B, obtained by restriction
then differentiation. This particular discarded image is never free
over momentum at the origin. For the new first-infinitesimal case
it is isomorphic to N itself. This is not a classification of all
strict maps to momentum-free modules.

## 1. The possible quartic kernels

Only J_4 matters: the kernel on the field cover consists of n with
D_3 n in J_4 tensor theta forms. A representative changed by J_3
already satisfies that condition. The maximal orbit is dense and
Γ reduced by [the chart proof](ORBIT-CUT.md). For all other
nonempty supports the reduced support is the Cartan orbit. Let I
denote its bivector ideal.

Take a highest weight linear coordinate x and highest bivector
quadratic b. Their weights are omega_5 and omega_2. The Cartan
orbit has coordinate function x nonzero somewhere. The bivector
does not vanish identically on Γ: on the five-mode vacuum plus the
first triple, pairing with the last two creations gives a nonzero
bivector (the two cross terms coincide). Thus in the domain Γ
the three highest products b², x² b and x⁴ are nonzero. Their
irreducible dimensions are 1144, 17160 and 28314 by [Weyl
arithmetic](plane.log). The sum 46618 exhausts Γ₄. The subspace
I²_4 of products of two bivectors is exactly the 1144: it contains
b² and has dimension at most 55·56/2. The 28314 survives on the
Cartan orbit.

If J_4 contains the 17160, then all translates (g x)²(g b)
vanish scheme-theoretically. On the local ring at a Cartan point,
g x is a unit in a local trivialization for a nonempty open set
of g. The corresponding g b span the entire 55 by density and
irreducibility. Thus the whole bivector ideal vanishes locally.
Saturation implies J=I. This step is why a nonsaturated truncation
is not covered. If J_4 is zero, the image is just the full
ambient image. These two cases are resolved in ORBIT-CUT.
Multiplicity one leaves exactly the 1144 alone to check.

## 2. Injectivity on the 1144 at non-null momentum

We show that D_4 has zero kernel on the subspace
I²_4 tensor theta forms at a geometric generic non-null p.
Work over an algebraically closed field in characteristic zero.
The spinor S has dimension 32. Write c(s) for the theta operator
contraction by s minus wedge by B(p)(s,-). These generate the
nondegenerate Clifford algebra with form -B(p). One may use a
single simple module F of dimension 65536 since the operator is
the same on every copy. Use the spin implementation of the
stabilizer G=Spin(10) of p on F. The orthogonal action on the
Clifford generators lifts because G is simply connected. No
physical multiplicity action is required. The matrix tested is
the linear map obtained by multiplying the quartic by the lambda
coordinates and applying their c operators.

For a totally isotropic plane L=span(l,n) in the eleven-vector
space put S_L=ker gamma(l) intersect ker gamma(n) on S. These
letters gamma denote the **vector** Clifford action on S, not c.
In a Witt basis fixing two occupied or two vacant bits shows
dim S_L=8. Every spinor there satisfies the vector quadrics:
the plane boost gives weight 1 on the spinors and no weight 2
in the vector. Its bivector lies in the one-dimensional weight-2
line spanned by l wedge n. The scalar multiplying this bivector
is not identically zero, by the vacuum plus triple example and
rotation of isotropic planes. Equivalently, rotate the Witt
plane formed by the last two annihilators in that example.

An element in the proposed kernel is a quadratic in the bivector
with values in F. Denote its value on l wedge n by w(l,n).
This is well-defined: any polynomial relation among the products
vanishes on that plane by the preceding nonzero scalar argument.
It is homogeneous of degree two in each vector. If all values
are zero the element is zero, since the plane evaluations separate
the irreducible 1144 (a nonzero equivariant evaluation family).
Evaluating D_4 at all spinors of S_L and cancelling the square
of that scalar polynomial yields

    c(s) w(l,n) = 0       for every s in S_L.                 (1)

In what follows it suffices to test planes with l perpendicular
to p and n not perpendicular to p: these form a dense open
set of planes. Every isotropic plane meets p-perp in at least a
line; asking also for n not perpendicular to p removes the planes
wholly contained there, so on this open set the intersection is
exactly a line.

### Fix l: a degree bound

Fix a null l in p-perp. Choose its Witt partner in p-perp as
well, and representatives n in the orthogonal nine-space X.
They vary on the null quadric in X. The sixteen-space
S_l=ker gamma(l) has boost +1/2 and is maximal isotropic for
B(p), by invariance and nondegeneracy. Use it as the annihilator
space for F. The vacuum has boost +4: each of sixteen annihilator
weights +1/2 contributes half its weight. Equivalently use the
centered number operators in the Clifford Lie algebra. The part
of exterior degree j in the complementary creators has weight
4-j/2. It identifies up to the vacuum line with exterior^j S_l^*.
Equation (1) puts that part in exterior^j Ann(S_L), separately
for each j because the operators in (1) are contractions.

The restriction of gamma(n) to S_l is the nine-dimensional vector
Clifford action on a 16-spinor. On any smooth conic of null
directions in a nondegenerate three-subspace of X it acts in eight
two-dimensional blocks. Indeed the complex three-generator
Clifford algebra has two simple two-dimensional modules, differing
by overall sign. In compatible bases its null matrix up to sign is

    [ -s t    s²  ]
    [ -t²     s t ]       on [s:t] in the projective line.

The kernel line is spanned by (s,t), hence has degree -1.
Its annihilator in the dual also has degree -1. Accordingly
Ann(S_L) along the conic is the direct sum of eight copies of
O(-1). The coefficient w has degree two in n, thus degree four
on the conic. Its j part is a section of copies of O(4-j).
It vanishes for j>4. Such conics pass through every null line
(extend to a Witt pair and add a nonsingular orthogonal vector).
Thus every value of w has boost at least 2.

The kernel is a G-subrepresentation. For an input of l-boost h
the output at fixed l,n has boost h+2: the torus sends l to
a l and fixes n, and the polynomial has degree two in l.
Consequently evaluation for this l, **as a function of all n**,
kills every input of negative boost. Its kernel is stable under
the parabolic fixing the line of l: a change n -> n+c l leaves
the wedge unchanged. Take the positive roots with l highest.
In each nontrivial G-irrep the lowest weight has strictly negative
first coordinate (the negative of the first dominant coordinate
in D5). The positive Borel generates the entire irrep from the
lowest weight. Hence evaluation kills every nontrivial irrep.
Varying l by G and using density eliminates them from the kernel.

### Fix n: exclude a scalar

Now fix null n with (p,n) nonzero. The common stabilizer of p,n
is Spin(9) on their orthogonal complement. The two null directions
in span(p,n) give complementary sixteen-spaces S_n and S_n' in S,
orthogonal and nondegenerate for B(p). To see this, the invariant
skew spin form pairs the opposite half-boost spaces, while
gamma(p) exchanges them isomorphically. Both restrict to the
16-spinor of Spin(9). Factor F as the graded tensor of the two
256-dimensional Clifford spin modules, putting S_n first.

For l null perpendicular to p,n, S_L is the boost +1/2 half of
S_n, maximal isotropic there. Its annihilator in the first spin
module is a single vacuum line of boost +2 (eight pairs). For
an invariant input, w(l,n) must be fixed by the transverse Spin(7)
and have weight +2 under scaling l. In fact the first vacuum line
as l varies is the equivariant line of l tensor l: the stabilizer
of the null line acts on the vacuum by the scaling character
squared. Its unipotent radical and semisimple part have no
characters. Choose one identification of these lines, then
transport it by Spin(9); it is independent of the transporter.
Equivalently the vacuum is the highest line in the traceless 44
inside the first 256. The resulting nowhere-zero vacuum vector
on the nonzero cone is homogeneous of degree two. On dividing
w by this frame the remaining spectator vector is regular of
degree zero on that cone, hence constant on the projective
quadric. This follows also by dividing locally by any nonzero
component of the frame, which gives agreeing ratios on overlaps.

That constant must be Spin(9)-invariant. But the second spin
module is 44 + 84 + 128, with no invariant. [Exact characters](plane.rs)
check this both by elementary weight expansion and by Weyl
alternation. Zero-weight multiplicity eight alone would not
have sufficed. Thus the invariant case vanishes as well, proving
the claimed injectivity.

## 3. Return to the field map

If D_3 v is in the 1144 at non-null generic momentum, it is killed
by D_4 and hence zero. In N it follows that [v] is generically
zero by the ambient comparison. N is torsion-free, so [v] is
zero already over T. The map to the cut image is therefore
injective as well as surjective. Its image is N, not T-free.

This closes **homogeneous saturated coefficient restrictions followed
by the unmodified D_3**. The conic calculation and characters are
controls on the proof, not a brute-force rank of the raw differential.
There is no assertion about operators with other theta contractions,
momentum-dependent constraints, the selected 117 alone, or general
strict irreducibility. No equation or physical normalization changes.

## Check on the domain of the argument

The kernel tested is inside **1144 tensor F**, not inside the bare
1144. The latter has no Spin(10) invariant, but the former has two.
Indeed orthogonal interlacing for (2,2,0,0,0) gives the three types
(2,j,0,0,0), j=0,1,2. A complementary maximal isotropic polarization
of S under Spin(10) consists of the two opposite half-spinors.
Hence F is the exterior algebra of one half-spinor (the determinant
twist is trivial). [Weyl alternation](plane_invariant.rs) on the
65536 weights counted with multiplicity gives one 770 at degree
4 and one at degree 12, with no 320 or 54; [output](plane_invariant.log)
uses doubled weights. Thus it would be incorrect to skip the invariant
step. What vanishes there is the evaluation of the **input** w itself,
not just its differential. The plane evaluations are jointly injective
before applying c. Likewise the parabolic argument uses a lowest
weight of each constituent of the tensor kernel, not representatives
of just the three bare types. No extrapolation from null pairs to a
non-null second plane vector is made.
