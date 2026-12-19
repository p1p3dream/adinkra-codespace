# Independent audit: rank120 image module at the generic null divisor

September 13, 2026. Mathematical audit, not a new GPU certificate.

## Conclusion with its hypotheses

The proposed Spin(9) character is justified for the **specialization of the
actual image module over a DVR**, assuming the pinned graded Clifford and
Spin(9) branching joins. It is not the character of the old pointwise image.
It supplies one candidate even invariant line, not yet a physical quotient.
The null radical and null-rotation actions are essential remaining data.

## 1. Use an actual flat localization, not an arbitrary curve

Let R=k[p] in characteristic zero, s=p², U the finite free ordinary scalar
module, and F=Fhat120. Localize at the generic height-one prime(s):

`O=R_(s)`, `M=im(F:U_O -> U_O)`.

O is a DVR with uniformizer s. Localization is flat, so this really is the
localization of the global image. Completion and any subsequent flat
coefficient-field/split-frame extension preserve that statement. By contrast,
`im F(p(t))` along an arbitrarily chosen curve is a separate image construction:
nonflat curve pullback need not commute with taking images.

At the generic nonzero null point one may choose a split null frame after
a flat extension. Lift a null vector v with p.v=1; then p-(s/2)v is null,
and its orthogonal complement with v gives an unimodular nine-dimensional
screen. The screen Spin(9) fixes the whole formal momentum family. This
provides a common group over O, not an assumed identification of stabilizers
at unrelated momenta. Spin lifts and splitting conventions must be retained.

M is a submodule of a finite free O-module, hence torsionfree and finite
free. Its rank is the existing generic rank

`65536*120=7864320`.

This already differs radically from rank65536 of the evaluated null symbol.

## 2. The reduced character and parity

The null Clifford form has a nondegenerate16-dimensional block. Over the
split DVR frame its associated Clifford algebra is a matrix algebra with
minimal graded module S_a of dimension256. The active Morita multiplicity
module

`K=Hom_(Cl_active)(S_a,M)`

is finite free of rank30720. Include the induced Spin(9) action on this
Hom space, rather than treating it as an ordinary multiplicity count.

At the generic fiber the32-charge simple Clifford module restricts to
`S_a tensor S_b`, where both256-dimensional factors have the pinned
Spin(9) content

`S_even=44+84`, `S_odd=128`.

The selected Spin(10)120 is in even parity and restricts to
`Lambda3(V9)+Lambda2(V9)=84+36` under the common Spin(9). Consequently

`ch K_generic = ch[S_b tensor (84+36)]`.

The torus weight summands of a free equivariant O-module have constant ranks.
Therefore the same character holds for K/sK. This argument requires the
actual common Spin(9)-equivariant lattice and the graded source identification;
generic rank alone would not determine this character or its parity.

The even scalar occurs once, from84 tensor84. There are no other equal
irreducibles in the relevant products, and no odd scalar. This is one
candidate even line. It is not a certificate that the full null SUSY algebra
annihilates it or admits a quotient onto the physical S_a.

## 3. Image-module fiber versus pointwise image

Tensoring the inclusion M into U_O gives the exact sequence

`0 -> Tor_1^O(U_O/M,kappa) -> M/sM -> im(F mod s) -> 0`.

The final image is the already computed pointwise null image, whose active
Morita multiplicity is S_a^*, with no Spin(9) scalar. Thus the new even scalar
in K/sK necessarily lies in the **hidden kernel** of specialization into the
ambient scalar fiber. It is not an additional vector secretly missed by the
old pointwise matrix calculation.

Multiplying F by s^4 changes its evaluated null symbol, but multiplication
by s^4 is an isomorphism of the abstract torsionfree image modules
`im F -> im(s^4 F)`. Their abstract image-module fibers therefore agree,
although their maps into U/sU differ. This is another reason the pointwise
rank cannot determine the image-module fiber.

The hidden module and its action, not just its dimension, must be computed
before assigning physical meaning to its invariant line.

## 4. What is required for a physical quotient

At s=0 the full algebra is

`Cl_active graded-tensor exterior(Rad)`, with dim(Rad)=16.

The Morita module K/sK carries16 odd radical operators. A quotient onto the
physical active module with trivial radical action requires an even invariant
functional on

`(K/sK) / [Rad (K/sK)]`.

A scalar in K/sK itself is insufficient: it may lie in the radical image.
Dually, a physical submodule would require a scalar in the radical socle.
These are different tests.

The full massless little group also contains the null-rotation vector group.
For the finite-spin physical interpretation its action must be trivial on
the proposed quotient. Thus one must also quotient by the null-rotation
images, or otherwise certify their vanishing. A Spin(9)-character argument
does not establish this.

No positivity, unitary massless representation, action, auxiliary elimination,
or local gauge resolution follows from character continuity alone.

## 5. A genuine finite valuation bound already follows

The existing polynomial identity is

`F²=c s^8 F`, with c a nonzero constant and therefore a unit in O.

Let L be the saturation of M in U_O, equivalently the intersection of its
generic image with U_O. On the generic image F acts as c s^8, hence this
identity holds on all of L by torsionfreeness. Therefore

`s^8 L subset M subset L`.

L is saturated and finite free. Every elementary-divisor exponent of the
inclusion M into L lies between0 and8. This is a real stopping bound for
this fixed lattice inclusion, not a theorem about arbitrary parent modules.
It suggests a finite normal-jet/valuation calculation rather than an
unbounded search. It does not by itself give the radical or null-rotation
matrices on the reduced scalar channel.

## 6. Restricting the source to C is a separate lattice choice

Let C_O be the localized actual two-constraint source, and
`M_C=im(F:C_O -> U_O)`.

Both constraints annihilate F globally: at generic nonnull momentum its
image is supported on |q|6, where both constraint prefactors vanish; the
polynomial identities then extend by density. Thus M subset C_O. Because
C_O is a kernel in a free ambient module, it is saturated. Hence L subset C_O.
It follows that

`s^8 L subset M_C subset M subset L`.

The two images have the same generic rank and Spin(9) character, and both
satisfy the valuation bound above. They need not be the same O-lattice or
have identical specialized radical actions. The restriction map, its actual
image, and its specialization must be kept explicit.

Likewise, C_O/sC_O need not equal the kernel of the naively specialized
constraint matrices. This is not an argument for replacing a source-module
fiber by a larger pointwise constraint kernel.

## Recommended next mathematical output

Freeze the localized image lattice (full U or restricted C), its graded
active Morita reduction, and the common null frame. Then identify the unique
even Spin(9) scalar class through the bounded0..8 valuation filtration and
test whether it survives radical and null-rotation coinvariants. An exact
nonzero scalar coinvariant would be materially different from the rejected
pointwise image. Its absence would be a bounded no-go for this lattice.
Neither outcome is established by the character calculation alone.

## 7. Actual operator, scalar constant, and normalization

The bound polynomial is

`A=Omega16(D)/256`,
`E6=q² product_(m in {1,2,3,4,5,7,8})(q²-m²s)`,
`H=q²(q²-4s)(q²-16s)(q²-64s)`,
`Fhat120=660 E6-135135 H A`.

The old operator satisfies `F120=s^4 Fhat120`. The identity used above is

`Fhat120²=c s^8 Fhat120`,
`c=1320*87178291200=115075344384000`.

It is bound by `results/scalar_120_mass_shell_factor_v1/sealed_report.json`
and the preceding rank120 projector receipt. The pointwise null result is
bound separately by `results/scalar_120_null_symbol_v3/sealed_report.json`.

Removing the common factor changes the map into the ambient fiber. It does
NOT change the abstract image module up to its canonical multiplication-by-s^4
isomorphism. The current lattice inclusion/valuation bound is specifically
for the normalized Fhat inclusion; the unnormalized inclusion shifts all
its elementary divisors by4 while leaving the abstract module unchanged.

## 8. Why precision modulo s^9 is enough

Use the normalized FULL-U image for this gate. Since L is saturated in U_O,

`L intersect s^9 U_O = s^9 L`.

The bound s^8L subset M implies s^9L subset sM. Hence

`M intersect s^9 U_O = s^9 L subset sM`.

Let `Mbar=im(Fhat mod s^9)` inside U_O/s^9U_O. This is the image of M in
that quotient, not an assumed tensor-exact image. The preceding intersection
identity gives

`Mbar / s Mbar = M/sM`.

Thus a calculation over O/(s^9), including the image and its s-multiple,
determines the intrinsic special fiber exactly. Modulo s^8 is not sufficient
in general: a generator whose elementary divisor is8 would disappear.
No coefficient beyond order8 is needed, provided all basis changes and
operator actions are integral and known to that precision. The active
Morita matrix units and invariant projectors must be truncated consistently;
using a generic basis with untracked poles invalidates this bound.

Any O-linear action preserving M and U acts on Mbar and its quotient. The
same9-jet precision therefore determines its special-fiber action. Merely
examining the zeroth-order symbol Fhat(0) does not perform this quotient.

## 9. Full null stabilizer and the three incoming amplitudes

There is one even Spin(9) scalar in K. The relevant incoming radical maps
have spinor16 type. K_odd=128 tensor(84+36) contains exactly two16 copies:

`16 tensor84=768+432+128+16`,
`16 tensor36=432+128+16`.

By reciprocity each contributes one. K_even=(44+84) tensor(84+36) contains
one vector9, from84 tensor36. The standard vector/exterior decompositions
exclude additional9 copies in the other three products. Thus two radical
amplitudes and one null-rotation amplitude are the complete possible maps
into the scalar, AFTER the representation and action joins are fixed.

Null rotations do not commute with the active Clifford algebra before
radical reduction: their commutator with an active charge is a radical
charge. One may subtract the corresponding inner even Clifford derivation,
constructed from one active and one radical generator, to define a commuting
Morita action. Alternatively first pass to radical coinvariants, where
this correction acts trivially, and then test the null-rotation action.
An uncorrected arbitrary action on the multiplicity factor is not enough.

The rotations must also have an integral lift that preserves the deformed
image lattice. In a null frame l.n=1, with

`p(s)=l+(s/2)n`, `v(s)=l-(s/2)n`,

we have v(s).p(s)=0. Therefore the Lorentz generators

`J_i(s)=v(s) wedge e_i`

fix p(s), preserve the image by covariance, and specialize to the full
null-rotation generators l wedge e_i. Their brackets contract to the
abelian null-rotation algebra at s=0. Using constant J_i(0) on every
nonnull member of the family would not have this preservation property.
Their integral action is covered by the same modulo-s^9 argument.

If all three correctly joined incoming amplitudes vanish, the unique even
scalar functional descends through radical and null-rotation coinvariants,
giving a quotient onto the desired active Clifford module at this generic
null-divisor fiber. If any amplitude is nonzero, that scalar quotient is
excluded for this lattice. Neither result supplies a global polynomial
resolution, origin control, or a completed supergravity formulation.

Bound seal hashes:

- Mass-shell factor/operator identity:
  `968723c397bdc85e76aa4ae4738aebd272da741287d5d33f579aff8025e033eb`.
- Pointwise null image, separately:
  `486047b63bea4ff2794c77f267ee59157192df4e94ca87e853fb8b83e53defe6`.
