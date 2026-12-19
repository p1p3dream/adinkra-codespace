# Next equation-track target: the two-three-form, one-gravitino Ward sector

Status: proposed experiment. No mixed fermionic cubic calculation has run.

## Why this sector first

The bosonic benchmark adopted the known Chern-Simons coupling as a
published input. The next useful step is to constrain that relative
coupling using the already fixed component supersymmetry laws, rather
than checking another isolated bosonic identity.

At cubic order, the supersymmetry variation with external content A,A,psi
receives contributions from exactly these field sectors:

1. h A A, through the known boson-from-fermion variation of h;
2. A A A, through the known variation of A;
3. A psi psi, through the known fermion-from-boson variation of psi.

Thus this Ward sector can be tested before constructing every hhh and
h psi psi coefficient. This is a sector reduction, not a claim of full
cubic supersymmetry.

## Inputs and normalization

Keep the bound field coordinates, gauge maps, Euler operators and all
32 supercharge matrices. The stored fermion-from-boson block is six times
the physical operator. All factors of six must be cleared explicitly.
The known metric-three-form vertex in the current kinetic convention is
-1/4 integral h^(ab) T_ab(F,F).

Start with a declared Pauli ansatz containing the familiar rank-six and
rank-two gamma structures contracted with F and two vector-spinors.
Do not claim completeness of those two terms without reducing possible
rank-four and gamma-trace terms under the chosen equivalences. Retain the
Chern-Simons coefficient as an unknown for this experiment.

Use Grassmann antisymmetry in the two fermion slots. In particular, varying
a field-only bilinear psi^T M psi gives two equal contributions when M
is antisymmetric. Retain full-index versus increasing-index factorials.

## Kinematics: avoid real collinear three-point degeneracy

Use a complex noncollinear null triple with p+q+r=0 and p.q=0. For example,
in metric diag(-1,1,...,1), choose contravariant vectors

    p=-e_0+e_1, q=e_2+i e_3, r=-p-q.

This matches the existing p_cov=(1,1,0,...,0) null convention for the first
leg. Every momentum index must be lowered explicitly before using stored
polynomial operators.

Let n=(e_0+e_1)/2, so p.n=1. The nilpotent Lorentz transformation
N=I+q tensor n_flat-n tensor q_flat sends p to p+q. Its spin lift is
S=I+(1/2) Gamma(q) Gamma(n). Verify these formulas on device before using
them to transport existing physical gravitino representatives to r.
The sign r=-(p+q) leaves the corresponding homogeneous Euler kernel
unchanged but does matter in momentum-dependent vertices.

Construct both complete 84-dimensional three-form physical spaces and a
complete 128-dimensional gravitino physical space, checking Euler equations,
gauge independence and gamma/longitudinal conditions in the declared gauge.
A restricted common-transverse polarization set may be used only as a
preflight to find informative rows, never as the final coverage certificate.

## Exact residual and deliverable

Evaluate the complete A,A,psi Ward residual for all 32 charges on the
chosen physical bases, as a small linear coefficient system in the declared
vertex parameters. Track its entire kernel. A nonzero minor can exclude a
coefficient combination; a proposed solution must pass every required row.

All coefficient construction and elimination must run on the GPU, using
exact Gaussian-integer arithmetic with denominators cleared and explicit
signed-integer overflow bounds. Keep transfers and host orchestration small.

The result is initially a certificate at the stated complex kinematics.
A global on-shell claim additionally requires a Lorentz-orbit/completeness
argument and treatment of the degenerate locus. Do not infer a polynomial
identity from a favorable evaluation alone.

Even a successful complete on-shell Ward sector is not an exported local
BV cubic deformation. The latter still needs gauge identities, the other
field sectors, and the nonlinear transformations or homotopies satisfying
(S_2,S_3)=0. Off-shell auxiliary completion and irreducibility remain open.

## Implementation refinement after the physical-frame preflight

The physical frames have passed and are bound in
scalar_polynomial_obstruction_and_threepoint_frames_v1. The Pauli gauge
Ward diagnostic is now a separate running prerequisite. It tests the
relative coefficient in the explicitly declared two-structure ansatz;
no result is assumed by the implementation outline below.

Write the Pauli ansatz with full-index contractions as

    g F_abcd psi_e^T C Gamma^(efabcd) psi_f
      + b F_abcd psi^a^T C Gamma^(bc) psi^d.

For increasing four-form coordinates the first structure has factor24,
and the second has factor2 on its increasing b,c sum. Fermionic variation
adds another factor2. If the gauge diagnostic finds b=12g, define M_hat
by the sum of these two increasing-index gamma structures. Then the
Pauli matrix is24g M_hat.

For each external A polarization, precompute M_hat(F) psi_r and the
six-times fermion-from-boson maps for the other leg. Their contractions
supply the Pauli contribution to A,A,psi variation. With the already
normalized hAA term, multiplying the Ward equation by4 gives

    -H +32g P +24lambda C =0,

where H is the full weighted metric variation against the cross stress
term, P is the sum of the two six-FB / M_hat contractions, and C is the
ordered-form contraction of the A variation with F_p wedge F_q. Lambda
is the coefficient of integral A wedge F wedge F. The coefficient factors
must be checked against explicit polarization and Grassmann rules before
they are treated as a normalized result.

The complete output has84*84*128*32=28,901,376 complex rows. Use dense
integer tensor-core products only for the actual contraction axis, with
explicit row-order metadata and small independent coefficient checks.
Raw input and output bounds must be proved before narrowing to int8 or
accumulating in int32. If any bound fails, do not silently clip or wrap.
The other kernels should exploit the two nonzero field-strength supports
per external three-form rather than enumerate dense zero tensors.

Find two informative rows and solve the remaining two coupling parameters
by exact minors. Verify the proposed solution on every output row. Avoid
large Gram determinants whose products can exceed signed64-bit even when
each coefficient fits. The published coupling is a comparison target,
not a value to hardcode into the residual producer.
