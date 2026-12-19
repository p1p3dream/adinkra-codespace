# Physical256 to null Fock256: frozen prerequisite gate

September13,2026. Exact convention join only. No scalar socle result.

Inputs are the pinned H1760MJ1 physical frame/gamma payload, SQPGATE1
canonical gamma payload, and NULLSUS1 complete physical null supercharges.
The physical ray is the covector(1,1,0,...), whereas the original anchor
frame sends canonical v1 to the other null ray. Set

    g_spin=i Gamma_z (Gamma_v1-Gamma_w1),    R'=R g_spin.

This Spin transformation swaps v1,w1 and flips z. Retain the whole
transverse frame change, not merely the momentum label. R2'=2R' obeys

    slash(p_phys) R2'=R2' (-2i Gamma_v1),
    R2'^T C_phys R2'=-2i C_can,
    R2'^T B_phys R2'=-4 B_can(v1).

All1024 entries of each identity are tested from actual gamma inputs.
The old BF maps are integral and the old fermion-from-boson maps carry
denominator6. Let Q6 denote6 times the physical supercharge and define

    D12_a=Pi_phys sum_alpha R2'_(alpha,16+a) Q6_alpha,

so D_a=D12_a/12 has exactly the canonical active D Clifford form.
The parity factor is essential: the transported physical Q form is
opposite to the D form. It is not a change of physical equations.

Eight successive annihilator numerators applied to the identity matrix
give a rank-one vacuum map. Global integer content is removed after each
step. A nonzero column supplies a vacuum. All256 creation-word columns
are generated in the fixed null120 Fock convention, initially using the
common denominator-clearing factor12^8, then removing one global content.
This constructs J: Fock256 -> physical256 without a large kernel solve.

A nonzero row of the vacuum map is the top dual functional. Multiplying
it by the creators complementary to each Fock state gives256 dual rows.
The exact product with J must be diagonal with nonzero Gaussian diagonal.
Divide by these explicit diagonal values and collect a common denominator
to obtain J_inverse=N/d. Verify both NJ=dI and JN=dI exactly, as well as
all1048576 entries of D12_a J=12 J g_a for a=0..15.

The vacuum parity sign is exported and every nonzero J entry must respect
that common parity join. It is not guessed from an unjoined character.
The last factor in an ordered tensor is transported by the DUAL map,
not by a second unqualified J. No compact physical Gram is used to infer
an inverse in this gate.

All scientific arithmetic is signed64-bit Gaussian integer CUDA with
explicit divisibility and overflow guards. No modular zero is promoted
to a rational identity. Host code handles IO, hashes and launches only.
A sign-mutated intertwining control must be detected. Run normal,
memcheck, synccheck and replay, requiring identical reports and payloads.
Preserve every failed preflight separately.

The resulting Clifford intertwiner is Spin(9)-equivariant for the
transported frame: both Spin actions induce the same action on the16
joined generators. Their difference commutes with the irreducible Cl16
module and hence is scalar; the semisimple Spin(9) Lie algebra admits no
nonzero scalar character. The required charge-frame action follows from
the explicit Spin transformation and pinned Lorentz-covariant physical
laws. An unrelated untransported physical transverse-frame action must
not be substituted.

This prerequisite does not compute q14, A14, N14, any image-lattice fiber,
an outgoing radical action, physical equation kernel, or irreducibility.

## Additional covariance and variance controls before acceptance

The producer explicitly checks all36 physical transverse Spin(9) Lie
joins. Let J2_phys be twice the Lie action on the actual independent
h,A,psi representatives: twice vector rotation on each tensor index,
and Gamma_i Gamma_j on a spinor index. The transported charge action is
L2=R'^(-1) Gamma_i Gamma_j R'. Using the canonical active metric h,
the Fock lift is K2=(1/4) sum(L2 h^-1)_ab g_a g_b. The exact scaled
check is8 J2_phys J=J K8, with K8=8K2. All2359296 entries must vanish.
This retains the z reflection and hence fixes the orientation relevant
to epsilon contractions. It is stronger than merely preserving the null
slash and bilinear. All16 transported lower/radical charges must also
vanish on the physical256, checked on1048576 entries.

The payload exports the ordinary symmetric invariant physical metric
G2=2G and I18=18G^-1, checking both G2 I18=I18 G2=36I. Its h block is
I+11^T on diagonal differences and2I on off-diagonals, A blockI, and
psi block given by its full nine-vector,16-spinor embedding. This metric
is not asserted to be a Q-adjoint form or a graded-symmetric superform.

Scalar14 trilinears are covariant in all three indices. Before using
an ordered vector-vector-covector circuit their FIRST TWO indices must
be raised with this G^-1, including the declared graded tensor-evaluation
sign. For an even J, coefficient transport is J^-1 tensor J^-1 tensor J^T;
J^-T instead describes the dual basis embedding in the opposite direction.
If the vacuum parity sign is negative, first declare and track the parity
shifts making the maps even. Do not apply ordinary transpose formulas to
an undeclared odd tensor-product map. The scalar14 transport is subsequent
work, not established by exporting J alone.

The exported charge matrix LC is2L2, not L2: the input inverse is Sraw
while the forward matrix is R2, so Sraw R2=2I. Accordingly liefock uses
LC h^-1 gg=K8, consistent with the preceding scaled Lie equation.

All new integer stages are bounded. Input controls require complex spin
frame entries at most8, canonical gamma entries at most2, physical gamma
entries at most1, physical representative entries at most64 and saved
charge-map numerators at most64. These imply finite signed64 bounds on
the small frame and charge contractions. The Lie-charge contraction is
bounded by65536 max(S)max(R); each atomic Lie-Fock coordinate receives at
most256 terms of size4max(LC). The producer bounds all LC entries before
that sum, then measures every one of the36 LF/LH blocks and checks both
512 max(LF)max(J) and2048 max(LH)max(J) before the Lie dot products.
Natural metric entries are bounded by the finite583-row representative
sum, and their inverse-product checks fit signed64 under the input bound.

The actual N[32,16] basis norm is measured, not presumed. It must be a
uniform1 or2 with zero off-diagonal Gram. The psi metric uses twice the
full representative Gram divided by that exact N norm, so its declared
normalization agrees with the independent16-spinor coordinates.

The factor i in g_spin is essential for Clifford norm+1. The unscaled
even product has reversed norm-1 and would flip the C congruence. The
producer uses R2'=i R2 Gamma_z(Gamma_v1-Gamma_w1) and inverse
S'=-i Gamma_z(Gamma_v1-Gamma_w1) Sraw. Their conjugation still swaps
the null rays and flips z; the scalar factors cancel in the Lie action.

## Canonical gamma bridge correction from failed preflights

The first two frame preflights exposed a pre-existing difference between
the anchor gamma convention and the SQPGATE1 convention used by null120:
Gamma_z agrees, whereas ALL TEN Gamma_v/Gamma_w matrices have opposite
sign. This follows directly from the saved short_action and matrices
producer formulas and is now checked on all11264 input gamma entries.
The physical R fixture joins the anchor convention, not SQPGATE1 directly.

Therefore the IMPLEMENTED composite frame, superseding the earlier
unbridged R'=R g_spin formula in this contract, is

    R2'=-R2 (Gamma_v1-Gamma_w1),
    S'=(Gamma_v1-Gamma_w1) Sraw.

One derivation first inserts the normalized bridge i Gamma_z, then the
normalized ray-swap i Gamma_z(Gamma_v1-Gamma_w1). Their product is minus
(Gamma_v1-Gamma_w1). It retains exactly the original target slash/C/metric
identities, the Pi_phys D factor, and the z-reflected transverse frame.
The failures are preserved; the expected identities were not weakened.

Preflight3 passed the corrected frame and then triggered the arithmetic
bound: the initial content divider used an unsigned gcd on signed entries.
Explicit signed division fixes that implementation error. The rejected
source and log are retained. Preflight4 passes with physical spinor basis
norm1, even vacuum, J maximum48, inverse numerator maximum32 and common
denominator192. Four validation modes are required before acceptance.
