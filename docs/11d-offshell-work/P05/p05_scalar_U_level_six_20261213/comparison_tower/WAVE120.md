# Where the point-supported loophole leads, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. What is constructed

There is a distinction between the intermediate-rank test in
[step 5](../../../../11d-linearized-offshell-program-20261201.md)
and a physically acceptable interpolation. Here is an existence
construction, **not** a component identification with ordinary
supergravity. It uses neither the selected pair nor a kinetic.
Work over rational T, the polynomial ring in eleven momenta over Q,
with the rational Lorentz form admitting a rational nonzero null
vector and the ordinary rational Spin, spinor and Clifford data.
Use finite modules, algebraic covariance, all 32 charges over T,
closure on the gauge quotient, and intrinsic equation fibres.

* First make a torsion-free pair of nonzero equal generic rank,
  with a single ordinary 256 on every nonzero null fibre, invertible
  first normal, and no non-null solutions. It passes the saturated
  intermediate-rank test over rational T. Its intrinsic kernel at
  zero can be made zero. There is no comparison to the selected
  pair inducing its wave by a regular strict map.
* If **vertex-supported fields are allowed**, a finite modification
  then gives exactly the ordinary constant H³ as intrinsic solution
  module at zero. The intermediate-rank test is unchanged. This
  disproves a universal intermediate-rank obstruction under just
  these weak tests. The new classes are explicitly supplied at
  zero; they are **not continuations of the punctured fields**.
  The modified field has a proper rank-zero saturated direct
  summand and a proper full-rank summand. It fails a no-torsion
  condition and local indecomposability. It is not a physical
  solution if either of those, ordinary gauge through zero,
  regular component visibility, or a reciprocal action is required.

## B. Proof

### Obtain a joint simple generic family

Let H be the polynomial Clifford order of supercharges with the
translation bracket. Its PBW basis makes it finite free. On the
generic norm shell r = p² over Q(r), a field of rational functions
in one indeterminate, consider the left regular H family. This is
the unconstrained scalar construction of [the bridge](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md).
On a geometric point H = End(U), and with the stabilizer Spin(10)
acting, U has character exterior algebra of a chiral 16. The
multiplicity of the left regular module is U*. It contains the
tensorial 120 = exterior cube of the ten-vector, from the exterior
square of 16 and its dual degree. Neither the right Fock levels
nor the resulting subspace are individual theta levels.

Use the **entire** 120 isotype first. It is Galois invariant: frame
changes can exchange spin nodes but fix the exterior cube. The
Spin implementer of the left simple is unique up to character,
and connected semisimple Spin has none. Concretely, transport the
isotypic subspace over the geometric shell by the transitive group.
Stabilizer invariance makes this a subbundle (pull it back along
the group orbit map to see the constant transported subspace).
Uniqueness gives descent over Q(r). This does not select a single
120 over Q by assuming split multiplicities.

Inside this nonzero bundle choose a nonzero rational Spin and
charge stable subbundle of **least positive rank**, allowing the
whole isotype. Existence is just minimization of a nonempty set of
positive integers. Such equivariant subsheaves and their quotients
on the shell are locally free, by generic freeness and transitivity
after geometric base change. Thus this choice has no rational joint
subobject of intermediate rank there. Its geometric character is
U times m copies of 120. The [census](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.log)
gives 1 <= m <= 2; we do not need to know which. Its rank is
7,864,320 m.

Take B to be the intersection in H with its generic subspace over
Frac(T). This is finite by Noetherianity, torsion-free, and Spin
and charge stable. It recovers the bundle on the generic shell by
saturation, since the shell quotient was locally free. Any strict
polynomial subfamily of intermediate generic rank would restrict
to one on that shell, impossible. The same is true for every
lattice below with this generic fibre. This is a statement over
rational T, not a geometric multiplicity-one claim. Torsion-free
equivariant modules here are bundles away from zero, by DVR
freeness and orbit codimension. The charge grading is supplied by
central Spin parity on the scalar order.

### A subquotient, not a socle assumption

Take a rational null point e and a second null vector f with
2(e,f)=1. The transverse Spin(9) fixes the line p = e + t f
pointwise. Restrict B to this affine line, which avoids zero.
Spin(9) multiplicities are constant: after splitting constants
the isotypic summands of the vector bundle are direct summands,
so have constant ranks. The generic line gives the above shell
character restricted to Spin(9), since r=t. Write S for the
transverse 16-spinor, F = 44 + 84 + 128 for the active simple.
As ungraded characters

    U restricted = exterior algebra of S = End(F),
    120 restricted = 36 + 84.

The middle identity is the Spin-equivariant Clifford symbol
isomorphism for S. On the null fibre strip the active matrix
factor using Hom_Cl(F,-). Thus the residual Spin(9) character is
m F* times (36 + 84), with **m singlets**, via the 84. Division
of characters is legitimate in the torus character domain.
This alone does NOT supply a little-group submodule.

Filter B(e) by powers of the ideal of the sixteen radical charges.
They anticommute through all labels with zero bracket, so power
17 vanishes. The filtration is stable for the charges and the
whole null stabilizer K. On each layer the radical acts trivially
and the null rotations commute with the active algebra since
they change labels only by radical ones. Filter further there by
taking null-rotation fixed spaces and iterating on quotients.
The fixed spaces are nonzero on nonzero layers by unipotence,
and stable for Spin(9) and the charges. On the resulting factors,
active removal is exact and leaves ordinary Spin(9) representations.
Additivity now locates a singlet in some factor. Equivalently,
there are K and charge stable subspaces

    R₀ inside R₁ inside B(e),   R₁/R₀ ≅ W,

where W is the ordinary rational wave with trivial radical and
null translations. For descent use the actual rational wave W
as source: Hom into the indicated rational factor is a solution
space of linear intertwining equations, and nonvanishing after
scalar extension implies rational nonvanishing. W is geometrically
simple for the active algebra, so such a map is injective. Take
preimages in the filtration. Central parity matches. Here one
uses the ordinary null wave as in the [stabilizer calculation](../../p05_117_reflexive_wave_vertex_20261208.md),
not an assertion that 120 is the physical 84. In particular there
is no claim that W embeds in the original full null fibre.

### Turn the flag into an arrow

Transport R₀ and R₁ to equivariant subbundles on the punctured
null orbit by the K action. For i=0,1 let B_i consist of the
elements of B whose reduction at the generic cone point belongs
to R_i there. These are finite invariant T-submodules with

    rB ⊆ B₀ ⊆ B₁ ⊆ B.

On the puncture this is exactly the preimage of the prescribed
subbundle under reduction: membership in a subbundle is tested
at the generic point because its quotient is locally free on the
integral orbit. Equivalently take the sheaf kernel of restriction
to the quotient bundle there and use the generic-point condition
to extend it. Localization commutes with the kernel into that
generic vector space. Thus B₁/B₀ embeds in a generic cone space,
has no point-supported torsion and restricts to W. The inclusion
B₀ -> B₁ is an isomorphism off the cone. At each nonzero null
point a local basis of B adapted modulo r to the flag exhibits
exactly 256 factors r and all others units. The kernel on the
fibre identifies equivariantly with W by lift, apply, divide by
r and reduce into the cokernel. This is the first normal, not
a pairing or a choice of stationary action.

As in [NONFREE117](NONFREE117.md) replace B₁ by
Y = B₀ + m_origin^j B₁, writing m_origin for the maximal ideal at
zero. Choose j >= 1 larger than an Artin-Rees bound for B₀ in B₁.
Then B₀ intersect m_origin^(j+1) B₁ is contained in m_origin B₀,
so B₀ -> Y is injective on the zero fibre as well. Only the
equation lattice changed and nothing on the puncture did. No
specific minimum j is claimed for this new pair.

### What the exceptional vertex can fake

Use the literal ordinary vertex module A = H³ of the zero-momentum
ordinary source with its induced action, character 1+65+165 | 32+320.
Equivalently take the zero-momentum pure-spinor cohomology in the
[ordinary comparator](../../p05_117_origin_ordinary_comparator_20261209/README.md),
with physical parity. The supercharges act there by theta
contractions, which anticommute with the differential and each
other. Take A over T/m_origin, not a constant free T-summand.
Set

    L = B₀ ⊕ A,      D(b,a) = b in Y.

This is a strict arrow for all 32 charges. At zero the kernel is
exactly A. Off zero A disappears, including on the normal traits.
Its presence is detected by the **module** kernel, of length 583,
precisely a point defect allowed by [INTRINSIC98](INTRINSIC98.md).
The cokernel is unchanged. The field gauge jump is at least 583
even just by generator count. Finite polynomial gauge presentations
exist: take a finite invariant generating space of L, or a free H
cover induced from it, and use generators of the actual relation
kernel as gauge. Closure holds on the quotient before imposing D.
Relations presenting A include all momenta times its generators;
these are not the ordinary gauge operators. No torsion-free claim
is made for L.

The selected generic pair consists of 560s, so any covariant
charge map from these new fields into either torsion-free selected
term vanishes generically by the different joint types and hence
vanishes. No ordinary comparison through those terms is used.
The [kinetic obstruction](AUDIT-KINETIC117.md) still applies on
the nonzero normal trait under its reciprocal Ward hypotheses.

## C. Independent small check and limits

[ten_wave120.rs](ten_wave120.rs) enumerates the 120 pairs of
chiral weights and the 120 triples of vector weights in D5,
compares their full characters, then tests the B4 restriction,
the full exterior character against F times F, and the three
singlet counts by a signed Weyl numerator. [Output](ten_wave120.log):
0,1,0. Compile with rustc --edition 2021 -O -C overflow-checks=on
in a new temporary directory. This does not compute a physical
panel or explicit matrices for the lattice choices. The argument
is existential. It does not realize a torsion-free field with
intrinsic ordinary vertex, nor settle the case allowing only
equation-side point defects or redundant equations.
