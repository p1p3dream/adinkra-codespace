# Relaxing the incoming tower to component fields

## The character budget

Keep only the following assumptions. Work locally at the origin, linearly, with algebraic Spin(11) covariance after complexification. M is a finite T-module, the actual quotient by gauge. The generic field representation has the strict geometric 32-charge brackets **modulo gauge**. At the origin take the ordinary parameter Tor data (1,11,98 in descending degree, zero higher) of [the tower problem](README.md) and require that physical field cohomology inside M/mM is the ordinary 583, as a spin representation. Do **not** require finite projective dimension over the charge order, a particular kinetic or a particular incoming superfield presentation.

Write S for the generic 65536-dimensional simple, N for its massive multiplicity. On a non-null line the generic Spin(10) character χ is S N. As in [the orbit argument](../first_slice/README.md) N is outer invariant. Let L(χ) be the unique virtual Spin(11) lift. Restrict an equivariant minimal **T**-resolution to the non-null line and compute the Euler character at its generic point. This point has full generic ranks by Lorentz covariance. Each free term has the same stabilizer character as its origin fibre. Hence, in the representation ring,

    M/mM = L(χ) + (11 + 55 + 32) − 11 + 1.
    A := (M/mM) / H³(0) = L(χ) − 65 − 165 − 320 + 55.

Here numbers inside characters denote irreducible spin representations (1 is the scalar). The 583 includes the scalar and the gamma trace. The Spin(11) 320 is the gamma-traceless vector-spinor. A is an actual representation, so every coefficient must be nonnegative. This necessary test does not assume that a list of auxiliary fields transforms separately.

## Minimum for this necessary test

The smallest possible dimension of N at the character level is **321**. Its inventory is unique:

    N = 1 + (16 + conjugate 16) + (144 + conjugate 144)
      = 1 + 10 tensor (16 + conjugate 16).

It would have generic field rank 21,037,056 in total. This is not an existence certificate.

* [components.rs](components.rs) with argument 4096 uses the short-root fold. It adds a positive contributor to a currently violated inequality, excluding earlier alternatives on later siblings to avoid permutation copies. The price per positive contribution gives a lower bound. [Screen](small.log).
* [components_audit.rs](components_audit.rs) uses the other chirality, shifted D₅ orbit signs and triangular inverse branching. It exhausts all 116512 integer inventories of mass ≤321 in the eleven available packages including the empty inventory. Higher weights cannot enter by the [first-coordinate bound](../first_slice/tail.log). [One passes](small_audit.log). For the 65, 165 and 320 the lift multiplicities are exactly one.
* [gate.rs](gate.rs) independently multiplies the full Laurent character and applies the B₅ denominator. [Result](gate.log): A contains **none** of the scalar, 165, 320, 462, or 65. It contains one copy of 32 and a highest weight (11,1,1,1,1) in doubled coordinates. The sum of its dimensions is 321·65536−495.

## Why the candidate fails for the proposed unconstrained parents

Now require a literal quotient of any number of unconstrained scalar, spinor, gamma-traceless vector-spinor and three-form superfields, with inherited geometric charges. Assume the physical subspace at the origin is charge-stable. The last condition is needed for A to be a module, not just a character. At the origin the charge algebra is E=ΛΣ, where Σ is the 32. Each raw term is free over E on its top-θ coefficient. A is a quotient of the direct sum of these free modules. Since it contains no scalar, 165 or 320, the corresponding generator maps are zero. Even the spinor generators cannot work, as follows.

Take the radical filtration of A by powers of the positive exterior ideal. The associated graded is a homogeneous quotient of copies of E ⊗ Σ: a surjection on modules maps each filtered term onto the corresponding term. Spin characters are preserved. At degree one Σ ⊗ Σ is the sum of ΛʲV for j=0,…,5 (V the eleven-vector). The only available types are

    L = V ⊕ Λ²V ⊕ Λ⁴V,    dimension 11+55+330=396.

This is a necessary upper envelope; retaining every such slot is not assumed. Taking duals (spinors are self-dual), any degree k≥1 covector in the quotient gives for each copy a tensor T in ΛᵏΣ* ⊗ Σ*. After contracting any k−1 exterior arguments it lies in L, by exterior multiplication of the degree-one relations. This also holds with mixing between copies since it is a restriction to each summand.

Split Σ into positive and negative 16-spaces for the first coordinate, of doubled weights ±1. If T has doubled first weight 11, components with a positive final slot have at least 10 positive exterior slots. Consider the remaining two arguments after fixing all but one exterior argument. The ++ block of the resulting matrix must lie in a 94-dimensional space: the transverse scalar, vector and three-form from L. It vanishes on each of the at least nine fixed positive vectors in its row slot by exterior antisymmetry. For a generic nine-tuple, those rows determine this block injectively. Hence T vanishes on the part with positive final slot, first on a dense open set and then everywhere by multilinearity. Only the indicated block and counts are tested; the fixed slots are pure weight slots.

For a negative final slot there are at least 11 positive exterior slots. Leave a positive one uncontracted. In the remaining mixed matrix the negative-row, positive-column block is already zero. The positive-row, negative-column block vanishes on at least nine fixed positive vectors. These restrictions determine the entire mixed block, so it too vanishes. Thus no such weight can occur. Degree zero alone has first weight at most one. This contradicts the 64064-dimensional constituent at (11,1,1,1,1).

## Independent checks on the two restrictions

In [head.rs](head.rs) the transverse Spin(9) spinor uses real signed Clifford matrices. The ++ decomposition has Clifford grades 0,1,3. In the mixed slot with reverse block zero, the surviving coefficient must be common to the symmetric and antisymmetric projections: the vector and two-form supply 9 and 1+36, and the four-form supplies 126+36. Only 36, grade 2, is common. The nine-vector tests have ranks 94/94 and 36/36 modulo 65521. As a control enlarging the first list to grades 0,1,2,3 loses injectivity ([log](head.log)).

[head_audit.rs](head_audit.rs) instead builds the original 32-dimensional spinor with five exterior bits. It checks the symmetric and alternating signs of all 396 Clifford tensors with the spin form. Over 32003 a different nine-tuple gives rank 94 on the ++ block. The joint negative-positive unrestricted and positive-negative nine-row test has rank **208**. This equals the entire mixed dimension 396−2·94; no common-grade assumption is needed. [Log](head_audit.log). Full-column minors at one tuple certify injectivity on a nonempty open in characteristic zero. Evaluation on slots can equivalently use the opposite signs of the dual torus weights.

**Boundary.** This excludes the character minimum for the listed parents, not every candidate above it. In particular it neither imposes a Ward action on an independent equation map nor rules out a constrained parent or a different origin spectrum. The 256 nonzero-null states and the matched-image defect 329273 are not used as origin counts.
