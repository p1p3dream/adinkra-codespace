# Thirty-five of the thirty-six width-eight inventories fail

This is the **separate** [homogeneous saturated kernel problem](ACTIVE.md),
not the scalar-parent gauge test. Keep its hypotheses including T-freeness
through zero. There are **106** inventory vectors left overall, not known
realizations. Of the 13 previously open at right weight eight, 12 more
fail. Only the missing singlet at right size 65535 remains at that weight.

## A test on the annihilator

At the non-null point write S=A tensor A as in ACTIVE, and consider the
annihilator of the right row space. For one D=44,84 or 128 it must be
contained in (A-D) tensor (A-D). It is stable under Spin(10). We show
that neither a 120 nor a 770 can occur in this annihilator, including
moving lines between copies.

Normalize the two Clifford halves by nonzero scalars at this one point.
The transverse Spin(9) acts on both halves by its real 16, denoted V.
Enlarge these simultaneous orthogonal rotations temporarily to Spin(16).
This is **not** assumed to preserve the candidate. It identifies Fock
degree j of S with exterior degree j of V, since the two chiral halves
for Spin(10) restrict to this same V and can be taken as the two isotropic
combinations of the normalized halves. Equivalently the diagonal Spin(16)
preserves these combinations. There is no determinant twist. Write A+
for 44+84 and A- for 128. These are the two half spinors of Spin(16);
identify each with its dual by a compact invariant form.

Both candidates are tensorial for Spin(9), hence sit in the sum of the
two same-parity squares. The Lie generators outside Spin(9) in Spin(10)
are off-diagonal on the two 16-planes (rotations between the distinguished
axis and the transverse axes). Their spin lifts are sums of one Clifford
letter in each half. Thus they exchange the two squares. A nontrivial
irreducible Spin(10) submodule cannot sit wholly in just one: all these
generators would vanish, hence so would their brackets generating Spin(9).
This already deals with D=128. In the other two cases the projection to
End(A+) must be nonzero and supported solely on End(44) or solely on
End(84).

The generic 120 lives only in Fock degrees 2,14 and the 770 only in 4,12
([packages](../mixed/sieve.log)). The projections to End(A+) intertwine
the diagonal Spin(16). Exterior degrees j and 16-j have the same
irreducible type. By the Clifford basis, End(A+) consists of grades
0,2,4,6 and one half of 8: complementary words identify on a half-spinor.
Consequently **any** such projection lies in grade 2 or grade 4,
respectively, even if a particular linear combination projects to zero.

## Grade 2

This is the Lie action of so(16). Its 36 acts nontrivially on both
44 and 84. The remaining 84 has nonzero cross projection, since otherwise
both blocks would be invariant under the whole algebra on the irreducible
half spinor. Each projection in question is injective on the indicated
irreducible summand. No nonzero subrepresentation here has the required
single-block support.

## Grade 4

Branching 770 gives 44,231,495. The 231 is absent from both diagonal
blocks. Each of 44 and 495 appears once per diagonal block and not in
the cross blocks. On End(A+) the two copies must come from Clifford
grades 4 and 8: one in 4 and none in 0,2,6, by the exterior characters.
Neither grade line equals a diagonal block line. Here is a normalization
check.

Use the compact Casimir with vector eigenvalue n-1. The embedding of
Spin(9) in Spin(16) has index two by the weight-square traces of the
16 versus 9. The Spin(16) Casimir on A+ is 30; the subgroup part on
44 is 18/2=9. The extra 84 generators have no 44-to-44 entries.
In the double commutator on End(44) the two square terms from those
generators therefore compress to 2(30-9), and their sandwich term
compresses to zero. Including the subgroup contribution, the compressed
eigenvalues on 44 and 495 are respectively 51 and 58. These lie
strictly between the grade eigenvalues 4·12=48 and 8·8=64.
The two decompositions are orthogonal in the compact form; in each
two-dimensional multiplicity space neither grade line can be a block
line. No invariance of the candidate under the enlarged group was used.

## Controls

[Products and Casimirs](parity.log) and [independent shifted characters
and Clifford norms](parity_audit.log) agree. For T supported on the 44
block, the squared Hilbert-Schmidt norm ratio of sum c_i T c_i is
16 + 8·9 - 2 C9(type). Indeed the 16 diagonal terms give the first
term. The ordered unequal pairs are twice the sum over i<j, with
c_i c_j twice the normalized generator. Only the subgroup contributes
to the compressed sandwich. The norm operator on grades 4,8 has
eigenvalues (16-2j)^2=64,0, giving grade-four fractions 52/64 and 24/64.
Dropping the diagonal terms changes both answers.

The [residual list](lane.log) uses indices 2 and 6 for these two
packages. The second check starts from the one-sided list instead and
counts unconstrained width-eight inventories meeting every level.
No positive verdict follows for the remaining singlet or lower weights.
