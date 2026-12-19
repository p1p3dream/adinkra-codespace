# A moving partial Cartan projection cannot have free image

Let B be the Cartan ring of [ORBIT-CUT](ORBIT-CUT.md), D the
unmodified differential on it, d its reduction at zero. Consider the
free cover B_3 tensor exterior theta and F(p)=P(p)D_3(p), where P acts
only on B_4, is regular at zero, and has covariant kernel on the generic
non-null orbit. Assume P is generically nonzero. Put C=im F. The
coefficient module B_4 is the 28314. Assume the finite-comparison
and Cartan-ring inputs of ORBIT-CUT. Work over the complexified
momentum germ. We show C cannot be free there.

## 1. What actually specializes

Along p=t e for any fixed unit vector, first take ker P(t e)
**over k((t))**, intersect with the coefficient lattice and then
reduce at zero. This is not ker P(0). In particular multiplication
by t to any power does not change this limit. More explicitly,
under the Spin(10) stabilizer the 28314 splits without multiplicity
into (2,2,2,2,j), j=-2 through 2. The generic kernel is the scalar
extension of a sum of these fixed summands, hence its saturated
limit is the exact same sum. The ray has generic rank: a nonzero
minor has a nonzero initial homogeneous part on some non-null
direction, and rotations and scalar reparametrization give the
claim on every such ray. Here and below P can itself be equivariant;
only the covariance of its kernels is used.

Let K be the actual kernel on the free cover. For any element of K,
d_3 on its constant term takes values coefficient by coefficient
in every such limit. The intersection is rotation-stable in B_4
and proper, hence zero by irreducibility. Consequently C/mC
**surjects onto** im d_3 by taking representatives. No injectivity
of an image into its target after specialization is claimed.

Suppose C is free. It has the same Spin(10) character at zero and
on the fraction field of this ray, by lifting an equivariant basis
of isotypic summands, or by taking the finite weight spaces of
the cover and the flat quotient. Write G for im D_3 on that
fraction field and Y for the kernel of G onto the generic C.
Y is stable under the 32 charges since projection does not act on theta.
The specialization G_lim of the saturated image lattice contains
im d_3 and lies in ker d_4 by the complex identity. It has character G.
In the semisimple Spin(10) representation ring this gives

    0 <= [Y] = [G] - [C/mC] <= [G_lim] - [im d_3] <= [H^4(B,0)].

At non-null momentum Y, if nonzero, is a Clifford module F tensor X,
F the dimension 65536 spin implementation for the nondegenerate
32 charges. The lift of the stabilizer to the Clifford spin group
exists since Spin(10) is simply connected. At boost in one of
its vector planes, sixteen generators have weight +1/2 and sixteen
have weight -1/2. Thus the vacuum has weight 4 and the remaining
weights are 4-j/2; a nonzero X has maximal weight at least zero.
In particular Y would reach boost 4.

## 2. Why the zero-momentum H^4 cannot reach boost 4

The regular sixteen-form section and socle in degree six are from
the [Cartan section](../../p05_full32_cartan_artinian_null_exhaustion-20261203.md)
and [socle check](../../p05_full32_cartan_artinian_equation_surplus-20261203.md).
At zero, the Koszul augmentation to the section is multiplicative
and a quasi-isomorphism by regularity. The Artinian algebra pairs
complementary degrees to its socle, and the remaining sixteen
theta letters pair by exterior volume. Koszul differentiation
is a derivation and the top functional kills boundaries. Thus
H^4 pairs perfectly with H^2, by multiplication into the unique
line of bidegree (6,16). The original multiplication is equivariant
and this line is trivial for the connected semisimple group. No
equivariance of the chosen section is required. It suffices to
bound absolute boosts in H^2.

View B as the D6 half-spin Cartan ring. Indeed each Cartan power
restricts irreducibly to B5 by interlacing the six equal absolute
coordinates, and products of the highest lines determine the ring.
The boost plane lies in the eleven-space. The remaining ten
directions in twelve give a D5 used for this calculation, **not**
the earlier stabilizer of e. Split the half-spin letters into
sixteen plus and sixteen minus, of boosts +/-1/2. Up to interchanging
the half-spin labels and taking consistent duals, the bidegree (a,b)
in B is the D5 Cartan product of highest weight

    a omega_5 + b omega_4 = ((a+b)/2 four times, (a-b)/2).

Indeed each product of the two highest lines is nonzero in the domain.
At total degree j the listed j+1 types already exhaust the dimension:
the D6 Cartan power first restricts irreducibly to the B5 fixing one
axis of this boost plane, then interlaces to precisely this D5 list.
Multiplication within these types is Cartan multiplication.

For fixed b=0,1,2 the module of these pieces over the polynomial
ring on the sixteen plus variables is Cohen-Macaulay of dimension
11. Here are the details. Use the D5 spinor tenfold G/P_5, ample
generator O(1) corresponding to omega_5, and the irreducible homogeneous
bundle E_b of Levi weight b omega_4 in the convention H^0 gives the
listed representation (or its dual throughout). Twisting by O(a)
adds a omega_5. The twist is Levi-dominant for every integer a.
For the [Borel-Weil-Bott rule](https://web.stanford.edu/~bvchurch/assets/files/papers/spinor_slices.pdf#page=7)
add rho=(4,3,2,1,0). All differences are positive. Pair sums with
the last coordinate are a+1 through a+4, and among the first four
they are a+b+3 through a+b+7, including a repeated value.
Thus for a>=0 there are exactly the desired sections, and their
section multiplication is Cartan multiplication. For a<0:

* a=-1 through -4 or a=-(b+3) through -(b+7) is singular;
* for b<=2 these intervals leave no holes before the tail;
* for a<-(b+7) precisely the ten sum roots are negative.
  Only cohomological degree 10 can contribute there.

The module therefore has all its sections in all twists, with no
negative-degree sections and no intermediate sheaf cohomology.
The section-module local cohomology sequence gives depth 11,
and over sixteen polynomial variables the projective dimension
is 5. This argument would fail already at b=3, a=-5.

In the zero-momentum Koszul complex take plus homology first,
in each finite strand of fixed polynomial plus exterior degree.
At ghost two the polynomial degrees obey a+b=2, so b<=2. A
surviving term has at most five plus exterior letters by the
projective dimension just proved. Its boost is at most
(a+5)/2 <= 7/2 even before subtracting minus letters. Subsequent
pages are subquotients at these positions. The opposite bound
follows by rotation. This proves that Y is zero.

## 3. Conclusion

If Y is zero the full and projected D_3 have identical generic
kernel and therefore identical kernel over the base, since their
targets are torsion-free. Their images are isomorphic as quotients
of the cover. The full one is not free by [ORBIT-CUT](ORBIT-CUT.md),
a contradiction. This uses no assumption that the Cartan complex
is generically exact in degree three.

[Checks](moving.rs) and [output](moving.log) include the actual
interlacing dimensions, singular twists, the b=3 negative control,
and D6/D5 dimension sums. The proof uses all twists, not an
extrapolation from the finite dimension checks.
