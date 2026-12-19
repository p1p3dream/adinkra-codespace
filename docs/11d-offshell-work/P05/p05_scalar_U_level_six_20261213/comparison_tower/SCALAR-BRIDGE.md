# One scalar submodule closes three Cartan systems

Assume the ordinary comparison and the received upper bounds of
[G-LOW](G-LOW.md), with the same completed characteristic-zero ring
T and [strict quotient contract](MIXED.md). Let G be the Cartan
projection of D3 and let A and T' denote the 45056 and 160160
operators of [ORDER2](ORDER2.md). On N the three kernels

    ker(G,A) = ker(G,T') = ker(G,A,T')

are the same copy of the **regular scalar theta module** H, up to
parity. None has T-free quotient. In fact **even a smaller kernel**
inside this one cannot have T-free quotient. This leaves G and the
second 4224 anchor D on the list in G-LOW; it says nothing conclusive
about systems without a G detector.

## A map in the reverse direction

Work over the complex numbers. Write S for the spinor (32), V for the
vector, and use doubled orthogonal weights. Regard lambda as a point
of S and c(s) as the opposite Clifford derivative with label s in S,
so D at lambda is c(lambda). We use antisymmetric PBW quantization:
a wedge of distinct orthogonal generators acts as their ordered
product. No power of momentum is inverted. Use the unique up to
scale nonzero equivariant tensor

    f in Gamma_3 tensor exterior^3 S

on the 1408. Indeed Gamma_3 = 4224 + 1408 (the cubic Cartan product
and the product of the highest bivector with a highest spinor;
both survive by [PLANE](PLANE.md) and exhaust 5632). Exterior cube
contains one 1408 with highest weight 33111 and no 4224. Apply
the three c's of f to H and project the cubic to N = coker D2,
giving Phi:H -> N. Use the odd shift for the odd operator so the
charge intertwiner is even. The formula D3 Phi is well-defined
on representatives since D3 D2 = 0.

G Phi vanishes: the degree-four PBW slots exterior^4 S, V times
exterior^2 S and Sym^2 V do not contain 44444. For the last two
the sum of coordinates is at most 12. A Phi and T' Phi vanish too:
their weights 53331 and 55331 are absent in exterior^5 S and V
times exterior^3 S; Sym^2 V times S has coordinate sum at most 9.
These are identities at every momentum, not a vanishing at the
principal symbol only. See [weight check](phi_bounds.rs) and
[log](phi_bounds.log), using the full Weyl denominator on the
weight multiset. The same reader sums the two signed D5 dimensions
of the G-LOW bounds (columns 2,4 of g_rank and 1 of g_joint, zero
based) over 126 positions. Each total is 65536 per simple, so
each generic kernel has dimension **at most 2^32**, the rank of H.

## Injection on the puncture

It suffices to prove D3 Phi injective on H at one nonzero null p.
The charge form at p has a 16-dimensional radical and complementary
nondegenerate 16-space U. In Witt coordinates the two halves are
the opposite boost halves of S, by the vector Clifford relation.
They are Spin(9) spinors. A nonzero charge-stable kernel necessarily
meets the joint annihilator of the radical: apply a longest nonzero
product of radical charges. On this annihilator all radical c's also
vanish, since their momentum wedge term is zero and they are the
same contractions up to sign. Thus all PBW words containing them
vanish there. The remaining c's act through the nondegenerate
Clifford algebra in 16 letters, after a common rescaling, hence as
copies of its 256-dimensional simple. This 256 is an algebraic test
space, **not a computation of the physical wave**.

Restrict lambda to x in U. The vector quadrics there are exactly one
quadratic x^t x, up to multiples: the boost leaves only the extreme
vector line and its pairing with p is nondegenerate. The extreme
cubic slice consists of the cubic polynomials on U modulo that
quadratic, since all three arguments are in the same extreme half.
The 1408 slice has highest weight 3111 for Spin(9), by deleting
the first coordinate of 33111 (take the corresponding extreme, or
its dual). It is the 128. The invariant pairing between this slice
and the opposite slice of the exterior cube is nondegenerate:
opposite extreme weights pair perfectly and the boost-three-halves
slice of the exterior cube uses only U letters. Equivalently f as
a polynomial map sends arguments of one extreme to wedge letters
of that same extreme. In particular its restriction is **not zero**.
The independent character calculation gives

    exterior^3 U = 128 + 432,   Sym^3 U = 16 + 128 + 672.

This leaves just one possible nonzero tensor up to overall scalar.
With symmetric Euclidean Spin(9) Clifford matrices gamma_i on U,
let c denote the column of its 16 generator letters. A formula is

    sum_{i != j} (x^t gamma_i x) (x^t gamma_j c)
                       wedge (c^t gamma_i gamma_j c).

All vector indices contract, and the two c's in parentheses are
exterior letters too. Equivariance follows from the Clifford vector
transformation and the invariant symmetric form. The formula is
nonzero even on x^t x=0 by the minor test below. Uniqueness therefore
identifies it with the required restriction, without any guess at
the sign of the spinor identification. Multiply on the **left**
by x^t c in the actual Clifford algebra to obtain D3 Phi at x.

### Two finite certificates

* [First](phi_null.rs), [output](phi_null.log): octonion signed
  permutations give nine symmetric Clifford matrices; all
  anticommutators are checked. At x=e_a+i e_b use increasing
  PBW order for three distinct letters, counting the last pair
  once (half the displayed tensor). On exterior eight use
  creation plus contraction and i times creation minus contraction.
  Stack the resulting matrices until rank 256 modulo 65521.
  Only gains and the first zero control are printed.
* [Second](phi_check.rs), [output](phi_check.log): generate a different
  real Pauli frame, use full six-term alternating coefficients, reverse
  the Fock sign strings and mix the 120 evaluation blocks into one
  square matrix. With m=(37a+53b) mod 256, send row i to i xor m,
  multiplying by (1+16a+b) and the bit parity sign of (19a+b) AND i.
  Its determinant is **6 modulo 257**, with i=sqrt(-1) sent to 16.
  The Clifford controls include rejecting a duplicated gamma. The
  upper-bound reader also rejects a dropped position.

These are reductions of Gaussian integer matrices, so a nonzero
minor suffices in characteristic zero. The two checks only require
injectivity, not equal minors in different bases. All three readers
use Rust 2021, optimized, overflow checks on, no arguments.

## Saturation, then the contradiction

Full column rank holds on a nonempty open and hence at a non-null
point as well. It is invariant under Spin rotations and nonzero
rescaling: scale p by t^2 and conjugate by t to the theta degree,
so c at t^2 p is t times the conjugate of c at p. Hence it holds
at every nonzero complex momentum. Equivalently the maximal-minor
ideal of D3 Phi contains a power of the vertex ideal (or is unit),
also after completion. In particular Phi is injective, and over each
height-one localization D3 Phi has a left inverse.

The generic kernel bounds are now equalities. If n is in one of
the three kernels, write n=Phi h over the fraction field. Applying
D3 and the local left inverses puts h in H at every height-one
prime. Thus h lies in H over T, since T is normal and H is free.
Equality in N then follows from its torsion-freeness. This argument
does not specialize a generic projector at the vertex.

Finally if ker q is contained in Phi H and N/ker q is T-free, a
T-retraction N -> ker q restricts to a retraction on Phi H. Thus
ker q is T-projective and so is N, contradicting the positive Tor
of [OPPOSITE](OPPOSITE.md). Generic containment suffices by saturation.
Independently, D3 is injective on the displayed scalar copy even at
nonzero null momentum, so it cannot supply the required null waves.
This is a restriction on specified strict quotient systems. No
conclusion about all gauge presentations or a global action follows.
