# Realizing the two central phases over rational momentum

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

This is an algebraic control for the **strong** generic rank test
of [PAIR-TOWER](PAIR-TOWER.md), not a solution of the simultaneous
problem. It realizes the cancellation of [CENTRAL-PHASE](CENTRAL-PHASE.md)
with the minimal two geometric contributions at bracket rank 32.
The natural unscaled lattice is torsion-free and has nonempty
**invisible** vertex. It has no punctured null wave. No positivity
or real rest-frame spectrum is imposed: the split skew eigenvalues
below are algebraic, not real rotation frequencies.

## B1. Spectral space

Use the ordinary rational eleven-vector metric. Let B be a skew
endomorphism with fixed characteristic roots

    0, +1,-1, +2,-2, +3,-3, +4,-4, +5,-5.

Take the reduced locus of such B and impose Bp=0. Use as tensor
operator the two-form Z=r Omega_B where Omega_B is the metric
lowering of B and r=p^2. Take no five-form. This is not the
incidence ring of PAIR-TOWER B3.

The B-locus is geometrically a single Spin(11) orbit: the nonzero
eigenlines pair in five hyperbolic pairs, and a reflection on the
zero line can adjust determinant. The zero-line projector P is
self-adjoint, since it is an even polynomial in B, and its image
is nondegenerate. The incidence space is the total space of this
line, affine, geometrically integral, dominating momentum since
a generic momentum can be the zero line after scalar extension.
This argument requires no real point or rational frame.

At fixed geometric generic p, D = Spin(10) has **two** orbits:
the full orthogonal group is transitive and the centralizer on
the ten-vector is a torus inside the special orthogonal group.
The two orientations are detected by

    c = volume coefficient of p-flat wedge Omega_B^5 / 5!.

Here p-flat means metric lowering. In a frame of paired eigenlines
the square of c is a fixed nonzero rational constant times r,
by the determinant of the metric and the product 1*2*3*4*5.
The orbits have opposite signs of c. The valuation at the prime
r is odd, so they are exchanged over the rational momentum field.
The same square-class test works on the generic norm shell.

## B2. A strict module on this space

Let P_j be the Lagrange polynomial projector of B at root j.
The five skew generators P_j-P_(-j), j=1,...,5, are rational
and commuting. On the spin labels their Lie actions have
eigenvalues +/-1/2. Their joint projectors define 32 line bundles
with the usual sign labels. Let A be the sum of the sixteen with
even negative count, A' the other sixteen, and l the all-positive
line. These are globally covariant; no choice of a square root of
r or of eigenvectors is needed.

The bracket b is the usual vector form at p plus the two-form
channel at Z, with the convention {Q,Q}=2b. It pairs only
opposite sign labels by torus invariance. On

    exterior(A) tensor l

act by creation for A, and contraction with 2b(-,s) for s in A'.
Take l odd so the spin centre gives the grading. This is a strict
regular action even when b degenerates. For generic full rank,
hold B fixed and put p=u p_* on the kernel line with p_*^2=1
over an algebraic closure. Then b=u b_vector(p_*)+u^2 b_tensor(B);
the leading matrix is nonsingular. Creation and contraction generate
the full matrix algebra at generic momentum.

Global sections are projective of rank 65536 over the incidence
ring, torsion-free over T, locally finite for Spin and of countable
infinite momentum rank. Every invariant generic subspace is a
module over the coordinate algebra: extract Z by the bracket and
divide by r to recover B. As in PAIR-TOWER B3, on each geometric
orbit this is a coherent submodule with locally free submodule and
quotient by transitivity. The full matrix algebra forces zero or
everything there. Exchange of the two orbits forces the **same**
choice on both over rational T. Thus both rank tests pass, and
torsion-freeness also forbids a nontrivial covariant local projector
with such a generic action. After orientation splitting the separate
orbits do give proper invariant subspaces.

For one fixed central lift g, the two oriented frames act on A
by i and -i respectively (inverting g swaps the assignment).
The all-positive line contributes the same respective phases.
Thus the two traces are i(1+i)^16 and -i(1-i)^16, namely
+256i and -256i. This is actual rational exchange, not just a
formal pair of characters. It does not prove the full restriction
condition of DIRAC-WALL B2.

## B3. Two failures of the integral lattice

The fibre at p=0 is the section space over the entire B-orbit,
nonzero by projectivity of positive rank over an affine scheme.
But for every nonzero null p the fibre is zero: a nonzero vector
on the kernel line cannot be null. No equation can recover the
ordinary wave and first normal from this field fibre.

In fact every regular scalar row at zero annihilates all sections.
The ambient endomorphism identity r P = p tensor p-flat holds on
the incidence space (check generically, then use integrality).
For any diagonal coordinate i in an orthogonal frame and any
section x, a T_m-linear row f therefore satisfies

    (+/- p_i^2)^n f(x) = r^n f(P_ii^n x)   for all n,

using unit diagonal metric entries, or their nonzero rational
replacements. Since p_i is prime to r, f(x) has arbitrarily high
r-valuation and vanishes. This proof uses only stability under
the indicated spectral **entry**, not all coordinates. Thus even
a changed lattice must give up regular action of that normalized
entry for a nonzero row to exist. Stability under the scaled Z
alone need not imply stability under P_ii.

## C. Checks

Sol turn 01a275b7-3a0e-74d2-a052-4d3f4c3c2e69 checked the orbit
exchange, projectors, twist, rank and null failure. The iterated
row identity is additional. [ten_pairphase.rs](ten_pairphase.rs)
checks 121 spectral projector evaluations, the opposite-label
rule, exterior traces and eigenvalue product. [Log](ten_pairphase.log).
Neither this calculation nor the smaller-cardinal repair in
[TRANSVERSE-TOWER](TRANSVERSE-TOWER.md) supplies a strong, visible,
wave-carrying model.
