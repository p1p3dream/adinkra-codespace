# Where the bracket fails: the ordinary rank-495 example

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

Change just the bracket test in the ordinary H branch of
[STRICT-VISIBLE](STRICT-VISIBLE.md). Allow a term factoring through
the equations, in addition to gauge. Keep the same submodule test
for the **specified representatives** of the transformations, on
the gauge quotient **before** equations. Then the ordinary linear
component example itself has no invariant intermediate generic rank,
even geometrically. No auxiliary, modified transformation, or
equation-of-motion identification of submodules is needed. This is
NOT strict closure, not an assertion for all representatives modulo
equations, and not a change to the ordinary-vertex result above for
strict models.

## B. Upstream identities and proof

Use the rational covariant component symbols of the
[linear bridge](../../../../adynkra-11d-linear-equation-bridge-20260912.md),
[binary closure](../../../../adynkra-11d-equation-complex-binary-closure-20260912.md)
and [component lift](../../../../adynkra-11d-component-curved-lift-proof-20260912.md).
Write G for the gauge map (there K), D for the normalized Euler
symbol (there E), q for the field transformations. The inputs are

    q G = G q_parameters,   D G = 0,   D^t = D,   D q = q^t D,
    {q_a,q_b} - 2 B_ab(p) I = G H_ab + J_ab D.

The last summand is zero on bosons. Transpose is at the same
momentum, not a variational adjoint. The fermion-to-boson block
is constant in momentum. These are archived polynomial identities;
no inference from a single physical rank is used to establish them.

Let L be coker G. The [ordinary complex](../../p05_117_origin_ordinary_comparator_20261209/README.md)
has the Koszul wedge tail on the three-form, and injective symmetric
and spinor gradients, so L has a free resolution of length at most
three. Away from zero the ranks of the gradients and wedge are
constant and L is locally free. Torsion could only be supported at
zero, impossible by depth at least 11-3 there. The rank is
583-(98-11+1)=495. All arrows vanish at zero, so H=L₀ has the
ordinary 583 and K is contained in H (indeed all linear components
of gauge images span the field space so K=L₀). This uses the
ordinary-kernel branch, not K=0. The
[ordinary normal calculation](../../p05_full32_ordinary_unramified_smith-20261203.md)
gives the 256 null kernel with simple normals. Non-null invertibility
on L follows at generic momentum from the same calculation and at
all non-null momenta by covariance and homogeneous block scaling.
The wave action is the ordinary one by construction and the
[physical closure check](../../../../adynkra-11d-physical-closure-and-auxiliary-defect-20260911.md).

### Recover the required arrows without a choice of spin basis

Fix the charge s and spinor t. By gauge preservation, on an input
vector-spinor x tensor t the two constant bosonic maps have values in
x sym V and x wedge Lambda² V respectively: set p=x. Linearity in
x forces them to be x sym b(s,t) and x wedge c(s,t), with b,c
independent of x. Indeed on two basis vectors use their sum: the
difference of the two symmetric multipliers is parallel to the sum
(use the quotient by the sum line); using their difference makes
it parallel also to the difference, hence zero. For forms the
coefficients of c_i and c_j away from both indices agree by wedging
the sum test with the sum. This glues all two-index coefficients
(indices containing the input axis are immaterial). Both recovered
maps are unique and equivariant.

In the Spin(11) spinor square the vector and two-form each occur
once (Clifford blades of degrees 0 through 5). Hence b,c are the
usual spin pairings with gamma_i and gamma_ij up to constants.
Neither constant is zero: otherwise the bosonic square modulo gauge
could not produce translations on that field at non-null p.

At a geometric generic p take the ten transverse axes orthonormal.
After quotienting longitudinal gauge the Spin(10) decomposition is

    1 + 54 + 120  |  16+ + 16- + 144+ + 144- .

These are pairwise inequivalent and occur once. The 16s come from
the gamma trace, the 144s from its kernel. In each chirality test:

* psi_i = gamma_i t on all ten axes gives a pure trace metric with
  nonzero trace and a three-form component 123 proportional to
  the pairing of s with 3 gamma_123 t.
* psi_1 = gamma_1 t, psi_2 = -gamma_2 t, all others zero, is
  gamma-traceless. Its metric has opposite nonzero diagonal
  coefficients for a suitable s, and component 134 of the form
  reads gamma_134 t up to a nonzero factor.

These are separate nonzero-map tests: s may vary. The blades are
invertible and the full spin pairing is nondegenerate. Thus both
16s reach 1 and 120; both 144s reach 54 and 120. The descended D
is a nondegenerate invariant pairing at this p. Its transpose
identity gives all reverse **dual** arrows. The three bosonic
types are self-dual and the chiral partners are exchanged, so the
graph is strongly connected. Any invariant generic subspace is a
sum of vertices by multiplicity one and must be closed under all
arrows. This leaves only zero and the full space. Local equivariant
charge idempotents at zero are trivial as well, by torsion-freeness
and passage to the generic fibre. To justify the stabilizer test for
a local summand, clear a common denominator on its rational matrix:
equivariance as a rational identity specializes at the generic point
and its stabilizer.

Finally 495 is not even divisible by 65536. The equation term cannot
be removed to obtain strict translation brackets on this module.
Only closure up to equations escapes here. The graph tests specified
q, not an equivalence class under q -> q + B D.

## C. Check and limits

[ten_boundary117.rs](ten_boundary117.rs) uses doubled D5 coordinates,
the Weyl dimension product and all 32 minuscule spin weights to check
the permitted edges and dimensions, then the transpose rule and all
126 nontrivial cuts. Removing both trace-spinor to form links and
their reverses disconnects it. [Log](ten_boundary117.log). The
nonvanishing proof above, not occurrence in a tensor product, certifies
the actual edges. Sol checked the unchanged charge proof in turn
01a27594-b00d-7a61-9b21-4aad17d4f919, including the direct
[bh and ba formulas](../../../../../cuda/null_offshell_closure_defect.cu#L12-L16).
No old physical coefficient job was rerun.
