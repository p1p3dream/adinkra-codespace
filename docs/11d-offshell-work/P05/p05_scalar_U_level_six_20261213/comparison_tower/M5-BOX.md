# Whole-box test with disconnected stabilizers and finite error

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Test for every remaining type

Keep the hypotheses of [M5-LOCAL](M5-LOCAL.md) A. This test is on
the **sum** X of the generic section characters, including all
conjugate factors and multiplicities. Given an allowed finite
character correction C, put Y=X+C and

    b_a = (1/2) <Y, |Delta|^2 Res chi_a>.

For Y to be the restriction of an honest admissibly restricting
G character it is necessary and sufficient that:

1. Y is invariant under the D diagram flip.
2. Every b_a is a nonnegative integer.
3. The sum of the stabilizer measures on components consisting
   entirely of elements with an eigenvalue one on the ten-vector
   pairs to zero with every restricted G character.

Here each measure is compact Haar on that part, with its weight
inside the **whole** subgroup, times the corresponding finite fibre
character (use the conjugate for the appropriate pairing convention).
Do not require pointwise trace cancellation on each component.
Conditions 1 and 3 concern different symmetries. In particular
the lift of minus identity does not describe condition 3.

For each surviving row in [M5-LEDGER](M5-LEDGER.md), condition 3
is automatic for connected H by the no-zero-weight torus. It is
also automatic if the identity component is a torus and the entire
group centralizes it: all components are translates of the torus,
and after simultaneous diagonalization every plane still has a
nonconstant character. Thus on L39 (trivial action group in
ten_m5local, no roots) it is automatic for every H. In the other
cases test whole components, not just the connected Cartan.
This reduces the box question to the three tests, not to a
finite list of low highest weights. Neither a torsion-free lattice
nor the physical equation follows even when all three hold.

## B. Proof

For a finite test f on G, sum the multiplicity of H_n in f times
the formal candidate with b_a copies of each a against t^n. By the
same coefficient identity as in [PAIR-BOXES](PAIR-BOXES.md) B2,
the result is the pairing of Y against Res f times

    ((1+t)/2) det(1-h|E) / det(1-th|E).

Use the finite-fibre integrals plus the integral for C on D.
At 0<t<1 termwise integration is legitimate by the polynomial
dimension bound on harmonics. As t tends up to one the multiplier
is uniformly bounded and tends to one except at an eigenvalue
one, where it vanishes. On each compact group component the
determinant is real analytic. Its zero set has measure zero
unless it is identically zero; this follows in coordinate boxes
by slicing one variable at a time using analyticity and Fubini.
There is no loss on C, since regular rotations with no eigenvalue
one exist in D.

If Y is a restriction then (1) holds by interlacing and (2) by
the disjoint Dirac endpoints. The resulting b_a are the original
multiplicities. The series at one equals the entire pairing with
Res f by interlacing for harmonics, so the lost contributions
must vanish. Conversely with (1)-(3), the finite limit for each
honest f is the required entire pairing. Nonnegative coefficients,
the trivial-type branching and triangular recovery in PAIR-BOXES
give admissibility and equality of all boxes. This proves both
directions. The eigenvalue-one test is insensitive to a finite
invisible correction of **any** size.

## C. Control and limitation

For the paired orbit the torus has no bad component; the two
remaining tests are verified to all orders in PAIR-BOXES, using
ten_pairboxes for the finite positivity factors. For a control in
the opposite direction, a measure of mass one at identity pairs
to one with the trivial representation and is completely invisible
to all endpoints. Thus coefficientwise inversion without the
last test would not be valid for general induced characters.
