# Chiral constrained-module benchmark for the reduction track

Status: analytic all-rank benchmark construction with completed exact
polynomial GPU conjugation and finite-rank sign checks.
This is a known four-dimensional mechanism, not a new11D prepotential.

## Reuse the existing action tests, do not repeat them

The saved old-minimal GPU tests already check E K=0 on3840000 polynomial
coefficients and the action/Hessian comparison on5760000 coefficients.
The uncompensated mutation has1064 residuals. Both saved global operators
have momentum degree4, with12 quartic entries. Do not reuse the older
unrestricted claim of a degree-two Hessian bound from the historical
narrative. The full coordinate join remains separately labelled.

The missing benchmark for the present reduction strategy is structural:
how a constrained compensator admits a prepotential while evading a
bounded resolution entirely by unconstrained superfields.

## Exact chirality at every momentum

Use two theta variables and two barred theta variables. Work over the
polynomial ring T in four independent bispinor momenta t_(a,b), in the
same normalization as the saved old-minimal probe. Write

    Dbar_b = partial_(bartheta_b) + sum_a theta_a t_(a,b),
    F = sum_(a,b) theta_a bartheta_b t_(a,b),
    G = exp(F) = 1+F+F^2/2.

F^3=0 because there are only two theta and two barred theta variables.
With left odd derivatives, partial_bartheta F=-theta t, so

    Dbar_b = G partial_(bartheta_b) G^(-1).

G and its inverse are finite polynomial matrices over T. Therefore the
chiral constraint Dbar_b sigma=0 is equivalent to independence of barred
theta after applying G^(-1). Every chiral sigma is G f(theta), with four
unconstrained coefficient functions f. This is global in formal momentum;
it does not invert box, select nonzero momentum, or discard zero modes.

The complex-conjugate construction treats the antichiral compensator.
The source convention differs from other common superspace conventions
by the stated normalization of t. Compare only after making that join.

## The complete pre-gauge tower is unbounded but explicit

Let U be the full16-component unconstrained scalar superfield. The chiral
projection is

    A = Dbar_1 Dbar_0 : U -> Chiral.

Represent symmetric dotted-spinor gauge parameters using two commuting
auxiliary variables z_0,z_1. At rank n the parameter space is

    U tensor Sym^n(C^2).

Define the differential from rank n to n-1 by

    delta_n = sum_b Dbar_b partial_(z_b).

It squares to zero because the Dbar anticommute while the z derivatives
commute. A delta_1=0. The augmented sequence is

    ... -> U tensor Sym^2(C^2) -> U tensor C^2 -> U -> Chiral -> 0.

The factors n from differentiating z^n are a convention for identifying
symmetric tensors with homogeneous polynomials, not missing gauge factors.

After conjugating by G, replace Dbar by partial_bartheta. Let b be barred
theta degree and n be z degree. Set

    delta_0 = sum partial_bartheta partial_z,
    h_raw = sum bartheta_b z_b,
    N = n+2-b.

Direct graded multiplication gives

    delta_0 h_raw + h_raw delta_0 = N I.

Both operators preserve N. For n>0, N>=n>0. Thus h=h_raw/N contracts
every positive-rank gauge term, with no momentum inverse. At n=0 the
only N=0 subspace is the top barred-theta coefficient. It maps isomorphically
to Chiral under A. On the kernel of A, N>0 and the same contraction proves
exactness. A section is sigma=G f(theta) -> G bartheta_0 bartheta_1 f(theta).
Conjugating the entire contraction by G proves exactness at every formal
momentum, including zero. No infinite sum of derivatives is involved.

This is an all-rank proof: the inequality N>=n is the induction/stopping
mechanism. A finite GPU grade check will only be a benchmark of signs,
normalizations and polynomial conjugation, not the proof for all n.

## Connection to the old-minimal benchmark

The compensator can be presented as a constrained chiral superfield, or
as A P for an unconstrained prepotential P with the above pre-gauge tower.
The existing supergravity gauge variation of the compensator is itself
a chiral projection of a spinor-gauge expression. It can therefore be
lifted to a variation of P, up to the pre-gauge kernel. Removing the chiral
constraint or omitting its pre-gauge redundancy changes the object.

A finite set of physical component fields does not make the displayed
unconstrained-superfield resolution bounded. This example shows concretely
why the finite-free support obstruction does not prohibit a constrained
prepotential construction.

Primary reference for the old-minimal prepotential and chiral compensator:
Becker et al., AppendixB, https://arxiv.org/abs/1709.07024 . The exact
unbounded resolution above is written out to fix the category and signs.

## What this does and does not suggest in11D

There is no direct Lorentz-invariant chirality projection on the irreducible
32-component Spin(1,10) spinor. In the restricted class of nonzero,
constant-coefficient Lorentz-covariant constraints linear in one spinor
derivative acting on an ordinary scalar U, the map from the spinor to its
target is injective by irreducibility. Its vanishing therefore forces
all D_alpha U=0. Their anticommutator then forces all partial_a U=0.
Only spacetime-constant solutions remain in that class.

This excludes a naive first-order scalar chirality analogue, not higher-
order constraints, momentum-dependent constraints, non-scalar parents,
extra geometric variables or a general constrained scalar-U reduction.
An11D proposal must specify such a difference before expensive maps are
built. The known spinorial/pure-spinor source remains a viable equation-
bearing constrained target; identifying it with a Gates scalar-U
subquotient is still a separate task.

## GPU benchmark receipt

fourd_chiral_resolution_benchmark_v1 passed all four modes. It checks
41472 full polynomial conjugation coefficients,20736 inverse coefficients,
and411840 raw-homotopy coefficients across symmetric ranks0..64.
Wrong conjugation signs produce40 residuals; the wrong homotopy sign
produces41856. The four exceptional N=0 inputs are exactly the top
barred-theta coefficients times the four unbarred-theta monomials at n=0.
All arithmetic is integer coefficient arithmetic on the GPU.

Every replay payload has SHA256
0a8fd3dbd67db44fd78ec986fba0677ed33db71b224baff6dd76a7e257a2f621.
The all-rank exactness claim uses the displayed contraction and N>=n,
not extrapolation beyond the tested grades. This result does not recover
a new11D constrained multiplet.
