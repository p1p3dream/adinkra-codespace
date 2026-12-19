# Independent unchanged-graviton retention obstruction

Read-only analytic audit. No GPU calculation is required. This does not
modify or retract the separately sealed generic-null physical submodule.
It tests whether the existing literal transverse graviton lift is already
that submodule's graviton inside the SAME image fiber.

## 1. The actual unchanged transverse input

The trace-inclusive lift has the form

    J_sigma(h)=U_sigma(STF h)+(21/11)tr(h)V_sigma,
    U_sigma(T)=iota(T)+sigma*(5120/13)T(p,p)
       [Omega20+2s Omega24+3s² Omega28+4s³ Omega32].

The precise scalar profile is in the
[smaller global graviton lift proof](adynkra-11d-smaller-global-graviton-lift-proof-20260913.md).
For h in the transverse Spin9 symmetric-traceless44, tr h=T(p,p)=0 along
the fixed deformation p(s)=v1+s w1. Hence J_sigma(h)=iota(h), a literal
theta16 vector, for either branch. No scalar correction is present.

The canonical spinor weight function in
[scalar_constraint_weight_basis.cuh](../cuda/scalar_constraint_weight_basis.cuh)
is spin_weight(index,axis)=bit(4-axis)?-1:+1. Thus indices0 through15
have first doubled weight+1, and16 through31 have first weight-1.
The bound null frame identifies the first half as radical and the second
as active. Every transverse44 tensor has first vector Cartan weight0,
because its vector indices are in the transverse9-plane. Equivariance of
iota and theta degree16 give, for each nonzero supported theta monomial,

    n_rad+n_active=16,       n_rad-n_active=0.

Therefore n_rad=n_active=8. The conclusion holds for the whole44, not
just a chosen highest vector. The old h0=iota(v1²) is NOT this transverse
highest vector when p is along v1; it must not be substituted for iota(v2²).
No dedicated8+8 support scan is needed once the bound equivariant embedding
and the explicit Cartan convention are retained.

Embedding dependencies:
[graviton descendants receipt](../results/scalar_polynomial_graviton_descendants_v1/validation_report.json),
SHA256 f0e05f4357c39529b49084103beb10b4a6a1625df3f09f02da058165fdc7c63b,
and its SCPGRAV1 payload SHA256
fe4f50543115ff9ff8ae10903c6411c06cf5bb7a6aa44141b4969b4bcc9ac6d9.
The [normalized invariant graviton projection receipt](../results/constrained_construction_graviton_dual_norm_v1/sealed_report.json)
binds the same unique65 embedding, with seal
695ba6f9dabb7ca78dddc5161529b17ee689336f1e320d82a318449641719dc8.

## 2. Exact cyclic-top parity transport

Let P_theta=(-1)^(radical theta degree), and let sigma_rad be the Clifford
algebra automorphism that negates radical D generators and fixes active D
generators. The fixed-frame bilinear has no active-radical entries:

    B_D=diag(s*h_rad,h_active).

Thus a radical D, with its actual derivative and theta-multiplication
coefficients, reverses P_theta. An active D preserves it. This statement
retains either coefficient's pinned sign and phase; changing a sign cannot
move an operator to the other theta block.

Use the cyclic regular-module identification

    Phi(X)=D_X Theta_top.

The radical degree of Theta_top is16, which is even. Consequently

    P_theta Phi(X)=Phi(sigma_rad X).

This is an exact intertwining identity, not a leading-degree estimate.
In PBW coordinates sigma_rad is precisely P_N=(-1)^N. Each PBW word's
leading differentiated top monomial has radical theta degree16-N; all
contraction corrections change that count by an even integer. The triangular
PBW/top-theta map has unit leading coefficients, so its inverse preserves
the same parity. The global regular-module argument is documented in the
[scalar-source saturation proof](adynkra-11d-scalar-source-saturation-bound-20260912.md),
section1. Degree16 being even is essential: there is no complementary-degree
parity shift here.

The actual saved Q/D sign is also compatible. In D-left quantization,

    Q_a X=-alpha(X)d_a.

Since alpha commutes with sigma_rad, applying sigma_rad to this formula
shows it commutes with active Q and anticommutes with radical Q, including
the displayed minus sign. This avoids replacing the saved action by
ungraded right multiplication or by a guessed transpose. In D-PBW symbols
the radical action is -epsilon+s*iota with the preceding active parity,
exactly as in the [operator contract](constrained-construction-scalar14-operator-coordinate-contract-20260913.md).
The possible constant phase in an alternative top-theta convention does
not change this parity identity; the actual action remains the pinned one.

## 3. Parity persists in the actual image fiber

The actual primitive A has eight radical generators in every nonzero term,
so it commutes with P_N. The quadratic q reverses P_N, while Fhat's remaining
factors are polynomials in q² and s. Hence Fhat, and its unit normalization
F, commute with P_N. Active Q also commutes with P_N.

It follows that M=im F and sM are parity-stable and that their intrinsic
fiber splits as

    M/sM=(M/sM)_+ direct_sum (M/sM)_-.

By sections1 and2 the literal lifted transverse44 is even. Therefore its
actual image class [F J_sigma(h)] lies in (M/sM)_+, if nonzero. Its entire
active-Q orbit remains even.

In contrast, the certified primitive scalar generator m has N degrees
3,5,7,9,11,13. Its nonzero intrinsic fiber class is odd. The physical
(44+84 | 128) module generated by its active-Q orbit lies entirely in
(M/sM)_-. This is radical PBW parity, NOT physical boson/fermion parity;
the physical module still has the stated even and odd field content.

Therefore the unchanged lifted44 image and its active-Q span have zero
intersection with the certified physical module. In particular the existing
literal graviton image cannot equal that module's nonzero graviton44.
This argument does not need to decide whether FJ itself vanishes.

## 4. Exact boundary of the obstruction

The physical submodule theorem remains valid. Its actual receipt is
[generic-null socle theorem](../results/constrained_construction_generic_null_socle_v1/sealed_report.json),
SHA256 0d5ba98896e8dfa6d9e5a0574e3a2c1f1a25f1e4de5011ed6244561cb71555cf.
All13 direct bindings were independently verified for this audit.

What fails is the unchanged graviton identification in the existing image
fiber. The argument does NOT exclude:

- a source correction with odd radical parity;
- a radical-Q descendant, which can change parity;
- a genuinely new parity-changing comparison/extraction map;
- a different lattice or source presentation.

An arbitrary new map from an even vector to an odd one is not forbidden by
linear algebra. It would be a new construction with SUSY, locality and
normalization obligations, not retention of the existing image vector.
The whole32-charge orbit must not be confused with the active16-charge
orbit used in this obstruction. No global equations or off-shell conclusion
follows from either the obstruction or the abstract physical submodule.
