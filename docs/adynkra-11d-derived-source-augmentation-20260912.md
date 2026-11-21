# Derived source identification by an explicit CE augmentation

Status: analytic comparison of the certified component multiplet with the
known gravitational-spinor superfield source, in the published derived
multiplet category. This is not an exported finite polynomial-momentum
chain map and not yet a pairing-preserving source comparison.

## Framework and scope

Use the derived-invariants/pure-spinor equivalence of Elliott, Hahner and
Saberi, Theorem4.3, with Remark4.2 for homotopy actions and Remark2.15 for
strictification. Its multiplets use local differential operators and a
strict geometric translation action. We use this theorem as an explicit
external categorical premise, not a new theorem proved by our GPU tests.
[Primary source](https://arxiv.org/html/2205.14133#S4.SS2).

Let Gamma=R/I, where R=C[lambda_1,...,lambda_32] and I is the eleven
quadratics f_v=lambda C Gamma^v lambda. Apply the fixed overall parity
shift for a fermionic scalar superfield, and the ghost shift for which its
lambda-degree3 physical coefficients have ghost number0. These are the
same shifts encoded by the component parity table and coordinate ghost
numbers3-i. Suppressing these overall shifts below does not identify a
bosonic scalar superfield with the fermionic ghost-number3 source.

## Actual derived-invariants complex

Let E be the1386-component coefficient space and replace formal p_v in the
certified curved operator by derivatives partial_(x_v). Introduce eleven
odd translation-cochain variables c_v and the CE algebra

    A=R tensor Exterior(c_0,...,c_10),  d_A c_v=-f_v.

The sign is a convention for the supertranslation bracket. On a
contractible affine spacetime neighborhood, form the strict dg A-module

    M=A tensor C_infinity(x) tensor E,
    delta=D(lambda,partial_x)+sum_v c_v partial_(x_v)
          -sum_v f_v partial_(c_v).

Use the standard super tensor-product signs. The constant-coefficient D
anticommutes with the odd c and partial_c operations, and commutes with
spacetime derivatives. Its verified square is sum_v f_v partial_(x_v).
The anticommutator of c partial_x and-f partial_c is the negative of this.
All other square terms vanish. Hence delta^2=0. This is the actual CE
complex of the component homotopy action, including the momentum terms,
not just its symbol at a favorable momentum.

## Explicit A-linear augmentation

Define epsilon:M->Gamma by the following operations:

1. project E onto its outer C0 scalar direction;
2. evaluate x=0 and c=0;
3. reduce the remaining lambda polynomial modulo I.

This map is A-linear because c acts trivially on Gamma. It is a chain map:

- the c partial_x term is killed by c=0;
- the-f partial_c term is killed modulo I;
- the only D row entering C0 is its H3 arrow, equal to the vector of
  quadrics f_v in the physical half-homotopy normalization;
- neither d nor q has any other row entering C0.

In particular, evaluation at x=0 alone would not be a chain map for a
general differential operator. The special C0 row and the ideal quotient
are essential here. They have both been checked in the bound artifacts.

## Why epsilon is a quasi-isomorphism

First work with the translation de Rham differential c partial_x, together
with D0=D(lambda,0). It retracts R-linearly onto R tensor E with differential
D0. Inclusion i uses x-constant, c-independent coefficients. Projection pi
evaluates x=c=0. Choose the negative radial homotopy h so that

    (c partial_x)h+h(c partial_x)=i pi-1.

On positive homogeneous polynomial degree N in x and c this is
h=-x partial_c/N; the smooth version uses the usual radial integral.
It lowers c-degree by one and anticommutes with D0 by the super tensor
sign. These operations act on the auxiliary CE resolution.

Now perturb by

    Delta=D(lambda,partial_x)-D0-f partial_c.

Every Delta term has at least one spacetime derivative or a partial_c.
Thus Delta i=0. Moreover Delta never increases c-degree, while h lowers
it. Therefore(Delta h)^12=0, uniformly, because there are only eleven odd
c variables. The perturbation series is finite; with the stated negative
homotopy convention its projection is

    pi'=pi sum_(k=0)^11 (Delta h)^k.

The perturbed inclusion is still i and the transferred differential is
still D0. Hence i:(R tensor E,D0)->(M,delta) is an R-linear quasi-isomorphism.
There is no infinite series in spacetime derivatives in this argument.

The composition epsilon i is precisely the augmentation of the already
certified zero-momentum free resolution, up to its specified constant
block rescalings. It is a quasi-isomorphism to Gamma. By two-out-of-three,
epsilon is a quasi-isomorphism. Since epsilon itself is A-linear, this
proves M is equivalent to Gamma as a dg A-module. The intermediate i need
not be A-linear; no such claim is used.

## Lorentz equivariance

The Clifford, charge, Q, gauge and Euler formulas are Lorentz tensor
formulas in the pinned Cartesian basis. The recovered constant homotopies
are also equivariant, even though their numerical recovery used selected
momentum axes. This follows from uniqueness:

- HB is unique since K_B(p) has no constant vector/two-form parameter in
  its kernel for all p.
- If two constant pairs(J,HF) solve fermionic closure, their differences
  satisfy deltaJ E_F(p)+K_F(p) deltaHF=0. For a coordinate momentum e_v,
  the gauge term has only vector row v. The verified transverse right
  inverse of E_F(e_v) then forces deltaJ_(u,w)=0 whenever u,w differ from v.
  For any pair(u,w) choose v different from both. Thus deltaJ=0, and then
  deltaHF=0. The right-inverse property was checked for all eleven axes.
- H2 is unique since p wedge a constant one-form vanishes for every p
  only for the zero form. H3 is unique by the final scalar lift identity.

A unique solution to an equivariant identity transforms equivariantly.
Radial contraction, origin evaluation and scalar projection are Lorentz
invariant. Thus epsilon is Lorentz equivariant as required by the theorem.

## What follows from the categorical premise

Applying the derived pure-spinor functor A_pure gives the comparison
zigzag

    A_pure(Gamma) <- A_pure(M) -> E,

where the left arrow is A_pure(epsilon) and the right arrow is the natural
comparison furnished by the equivalence theorem. For the homotopy action,
use its stated extension/strictification. The source on the left is the
known fermionic scalar pure-spinor superfield, with differential lambda D
in the matching supertranslation-sign convention.

This identifies the component multiplet with that known source in the
published local derived multiplet category. The comparison is not inferred
merely from equal physical dimensions or equal Lorentz inventories.

Important remaining distinctions:

- This note has not exported and independently coefficient-checked a
  finite polynomial-symbol chain map, its inverse and its homotopies.
  The auxiliary radial contraction is not asserted to be a polynomial
  inverse of a momentum operator on the original field complex.
- No p component is inverted, no null-cone-only restriction is used, and
  the full zero-momentum resolution enters the proof. Nevertheless this
  categorical claim must not be silently strengthened into an assertion
  about a more restrictive polynomial-symbol homotopy category.
- The comparison is not yet shown to transport the source's cyclic pairing
  to our specific component BV pairing. Both having pairings is insufficient.
- No nonlinear interaction, finite auxiliary completion, ordinary scalar-U
  reduction or irreducibility theorem follows from this equivalence.
