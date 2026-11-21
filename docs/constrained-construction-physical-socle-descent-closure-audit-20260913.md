# Physical socle: descent, open-orbit gluing and polynomial closure

Analytic assessment only. No GPU job, equation matrix or global degree bound
is produced. The input is the separately proved unique even physical
submodule in the split generic-null image fiber, not a character-only guess.

## 1. Algebraic carrier before completion

Over the complex coefficient field set R=C[p_0,...,p_10], s=p², A=R/(s),
M=im(Fhat:U_R->U_R), and N=M/sM as an A-module. The global polynomial
operator Fhat is Lorentz-covariant and commutes with the supertranslation
action. Thus M and N are finite algebraic equivariant modules. Completion
at the null divisor is a flat computational interface to this carrier;
it is not a replacement definition by a possibly nonalgebraic formal family.

Let X be the nonzero null cone. G=Spin(11,C) acts transitively on X. The
stabilizer of a fixed nonzero null vector is

    H=Spin(9,C) semidirect U_9,

where U_9 is the connected unipotent null-rotation group. There is no
additional scaling torus in the stabilizer of the VECTOR, as opposed to
its line. Scale changes of nonzero null vectors are realized by G.

The coherent equivariant sheaf N|X is locally free: generic freeness gives
a nonempty locally free open subset, and its complement is a closed
G-invariant subset of the single orbit. Hence that complement is empty.
This applies to the intrinsic image fiber, not the pointwise image of Fhat.
Its rank is7,864,320 by the existing generic image rank.

## 2. Why the physical subspace descends and glues

The [sealed socle proof](../results/constrained_construction_generic_null_socle_v1/sealed_report.json)
has SHA256
0d5ba98896e8dfa6d9e5a0574e3a2c1f1a25f1e4de5011ed6244561cb71555cf.
It proves an actual nonzero physical submodule S, with field content
(44+84 | 128), killed by radical supercharges and null rotations. The
active-Cl16/Spin9 multiplicity of this EVEN physical isomorphism class is
one, so there is exactly one image of an even embedding S into the generic
fiber. This is uniqueness of a SUBSPACE, not of a normalized generator.

The canonical description is the sum of images of all even homomorphisms
from the physical simple module. Since the Hom space is one-dimensional,
that sum is its unique256-dimensional image. It is independent of the
active-Clifford idempotent, complementary null vector, Fock basis, scalar
normalization and auxiliary degree grading used to prove existence.

In a split field extension this unique subspace is preserved by descent
automorphisms of the ambient algebraic module, because they preserve the
physical isomorphism class. Therefore the IMAGE descends as a vector
subspace; no choice of a normalized physical intertwiner is required.
Possible twisting of such an intertwiner must not be confused with descent
of its image.

For completeness, algebraization is not being inferred from formal series:
the generic subspace is the unique physical Hom-image in a finite algebraic
representation. Its defining intertwining equations are finite linear
conditions over the function field after a split frame, and uniqueness
descends their image. It therefore defines a rational Grassmannian section
of the algebraic bundle N|X. On a nonempty open subset it is an algebraic
rank256 subbundle. G-translates extend this section over X; two extensions
agree on their dense overlap by uniqueness, hence everywhere on that
overlap. Transitivity supplies a cover of X by these translates.

Equivalently, in the standard equivalence between equivariant bundles on
G/H and representations of H, the unique H-stable physical subspace in a
fiber determines G times_H S inside N|X. Null-rotation vanishing is essential
here: it supplies the full H action, not merely a choice of Spin9 Levi
subgroup. Connected unipotent U_9 acts trivially because its Lie algebra
acts trivially in characteristic zero. Radical supercharges also vanish,
so the subbundle carries the physical null-supertranslation module.

Conclusion: there is a CANONICAL IMAGE SUBBUNDLE K_X of rank256 over the
complex punctured null cone. Canonical does not mean it is trivialized,
has a canonical basis, or comes with globally polynomial component rows.
The statement concerns this even physical isomorphism class. It does not
exclude additional socle constituents of different types.

## 3. Real structure: precise remaining interface

Uniqueness makes a compatible real structure sufficient, but it does not
create an unverified real structure. One must pin an antilinear involution
on the actual source, momentum and charge conventions that:

1. squares correctly on the underlying real field module;
2. preserves the Lorentz and supertranslation action;
3. carries im Fhat to itself;
4. preserves the physical (44+84 | 128) isomorphism class.

The Gaussian physical/Fock joins alone are not a proof of these conditions.
In Fourier conventions conjugation can exchange p and -p, rather than act
fiberwise at p. That convention must be recorded. A harmless nonzero
constant factor in the conjugated Fhat still preserves its image, but an
unproved transpose or fermion reality sign is not harmless.

Once these conditions hold, uniqueness forces conjugation to preserve K_X,
so descent of the image follows automatically. There is then no additional
scalar-phase cocycle obstruction for the subbundle image. An explicitly
normalized real field identification can still require a separate choice.
For the connected physical real Lorentz group, future and past nonzero
null cones are separate orbits; a Fourier reality map can relate them.
This note does not choose that real structure silently.

## 4. Two canonical finite closures, with different origin data

Let eta be the generic point of the irreducible affine null cone and K_eta
the descended physical subspace of N_eta. There are two natural choices.

### Closure inside the original intrinsic fiber module

    K_sat={x in N : x_eta belongs to K_eta}.

Since A is noetherian and N is finite, K_sat is finite. Its quotient
C=N/K_sat is torsionfree: if a nonzero element of A kills a quotient class,
its generic class is already zero. This closure contains ALL A-torsion of
N, whether or not it has physical meaning. Such torsion is supported at
the origin because N|X is locally free and G acts transitively on X.

### Torsionfree carrier first

Set N_tf=N/Tor_A(N), and define

    K_tf={x in N_tf : x_eta belongs to K_eta}.

This is finite and torsionfree, and N_tf/K_tf is torsionfree. The relation is

    0 -> Tor_A(N) -> K_sat -> K_tf -> 0.

The two choices restrict to the SAME K_X but have different origin data.
Neither should be substituted for the other without a stated convention.
Both are Lorentz/SUSY stable: the generic physical space is intrinsically
stable, and the actions preserve the ambient algebraic modules. Their
intersection definitions therefore preserve the actions.

## 5. What polynomial existence gives, and what it does not

A finite torsionfree module C over the domain A embeds in A^r for some
finite r: choose coordinates in C tensor Frac(A), take finite generators,
and clear their finitely many denominators. Therefore the quotient map
N->C followed by such an embedding is a finite polynomial module map with
kernel K_sat. An analogous statement holds for K_tf in N_tf.

Thus abstract finite polynomial equations on these PRESENTED modules exist.
They are not yet computed. In an equivariant version, one can take a finite
set of separating A-dual rows and its finite-dimensional rational G-span;
evaluation into the corresponding finite free representation-valued module
is equivariant and has the same kernel. This uses the algebraic G action,
not averaging numerical rows over a noncompact group.

This existence statement supplies no explicit generator list, relation
matrix, degree bound, efficient stopping certificate, or field-normalized
Einstein/Rarita-Schwinger/three-form equations. Lifting to a free presentation
of N introduces its existing image-module relations, which must be kept.
It does not turn the carrier into an unconstrained free collection of
physical fields.

At the origin the null orbit changes and supertranslation rank degenerates.
Neither closure is proved locally free there. Tensoring its inclusion with
the residue field may destroy injectivity through Tor, and the origin fiber
can contain extra generators or relations. A kernel's fiber need not equal
the kernel of the specialized equation matrix. These issues are not fixed
by uniqueness on X or by clearing denominators.

## 6. Construction meaning and next bounded choice

The complex open-orbit theorem upgrades generic-frame existence to an
intrinsic Lorentz-equivariant physical subbundle. It does not repair the
[unchanged-graviton retention obstruction](constrained-construction-graviton-retention-parity-audit-20260913.md):
the old literal graviton image is still in the opposite radical-parity
sector in the chosen frame.

The remaining useful choices are concrete, not another representation scan:
choose and certify an actual physical field/extraction identification for
K_X; pin the real involution if a real formulation is claimed; then select
which origin closure and finite presented equation/gauge realization is
intended. The abstract closure argument is not a computed regularity bound
or an off-shell irreducibility theorem.
