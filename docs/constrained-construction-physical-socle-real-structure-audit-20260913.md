# Explicit real structure preserving the physical image

Bounded analytic audit of the existing exact joins. No new GPU job and no
primitive-coefficient resummation are needed. This note supplies a real-form
interface for the already constructed complex image bundle. It does not
identify its fields with the old unchanged graviton lift.

## 1. Bound matrices, including the previously dangerous sign

Use S and R=S^-1 from the source-pinned H1760MJ1 payload, with physical
real signed-permutation Gamma matrices and real charge matrix C_phys.
The physical vector map M and inverse are in the sealed anchor physical
join. Write G_a for the SQPGATE1 canonical gamma matrices, A_a for the
anchor gamma matrices, and H=G_z. The separately checked bridge is

    G_a=H A_a H,       H²=I.

This fixes the fact that all ten null-basis gammas differ by a minus sign,
while gamma_z agrees. The joined physical identities are

    R A(p)=slash_phys(Mp) R,
    R^T C_phys R=-(i/2) C_can,
    M^T eta M=G_vector.

Here slash_phys uses the LOWER physical momentum contraction, eta M, not
an unannounced upper-vector substitution. Also

    H^T C_can H=-C_can,

which follows from symmetry of C_can G_z and antisymmetry of C_can.

Define the constant Gaussian spin/charge map

    K=(1-i) R H.

Then, using (1-i)²=-2i, all signs and scales cancel exactly:

    K G(p)=slash_phys(Mp) K,
    K^T C_phys K=C_can,
    K^T [C_phys slash_phys(Mp)] K=C_can G(p).

Thus K is an isometry of the ACTUAL Clifford charge bilinears for every p,
not only at the previously tested real null ray. Reusing R alone would
miss the imaginary charge-form factor; reusing R without H would miss the
SQPGATE1/anchor gamma convention.

## 2. Explicit pointwise Majorana involution

For a canonical momentum p and spinor charge label chi define

    p^rho=M^-1 overline(Mp),
    chi^rho=J overline(chi),       J=K^-1 overline(K).

This maps the fiber at p to the fiber at p^rho. It squares to the identity
because it is transported ordinary conjugation in the physical coordinates.
The preceding bilinear isometry gives

    B_can(p^rho)(chi^rho,psi^rho)
       =overline(B_can(p)(chi,psi)).

Consequently it extends to an antilinear involution of the Clifford family,
with D(chi) mapped to D(chi^rho) in the conjugate-momentum fiber. The saved
Q action Q_chi X=-alpha(X)d_chi is intertwined with Q_chi^rho, since alpha
and its real overall minus sign commute with this involution. There is no
replacement by ordinary right multiplication.

The ordinary scalar module receives the same real structure through the
exact cyclic PBW/top-theta identification. Relative to coefficientwise
conjugation on the physically normalized theta top form this can include
the constant determinant phase of K. That phase is explicit, has modulus
one under conjugation, and is removed by normalizing the top form with
its determinant. It does not change any image submodule. This is a fixed
algebraic convention, not an unstated reality assumption on Cartan arrays.

## 3. Actual primitive A is fixed, not sent to its negative

The frozen Majorana recipe uses

    B_Maj=Gamma_E(2) Gamma_E(4) Gamma_E(6) Gamma_E(8) Gamma_E(10).

Its columns satisfy B_Maj overline(S)=S, so

    S overline(R)=B_Maj.

The matrices H and B_Maj are real in the pinned canonical Pauli coordinates.
Since overline(1-i)/(1-i)=i, the explicit charge involution is

    J=i H B_Maj H.

This is a COMPLEX SPIN element in the32-dimensional spin representation.
Indeed H B_Maj H is a product of an odd number of unit Euclidean gamma
vectors. The eleven-dimensional Euclidean volume element is represented
by a scalar +i or -i and is itself an odd gamma product. Multiplying the
odd product by i therefore realizes an even product of unit vectors,
up to the central sign. It lies in Spin(11,C).

The canonical quadratic exterior invariant and the actual primitive
sixteenth-degree invariant have real coefficients in their bound payloads.
They are invariant under this Spin group. Hence the above conjugation fixes
their symbols exactly. Weyl quantization is functorial under the Clifford
isometry, so it fixes the operators with their actual normalizations:

    q^rho=q,       A^rho=A,       s^rho=s.

The normalization A=Omega_primitive(D)/256 is real and is retained.
There is no appeal to uniqueness of the primitive invariant line and no
possibility of silently replacing it by another invariant combination:
the actual exported vector is Spin-invariant and has real integer entries.

This distinction is decisive. Sending A to -A could exchange the selected
rank120 image with its complementary image. The explicit Spin-element
argument proves that does NOT happen for this involution.

## 4. Fhat and its actual image descend

The bound polynomial formula is

    Fhat=660 E6(q²,s)-135135 Hpoly(q²,s) A.

Both E6 and Hpoly have real coefficients. Therefore

    rho Fhat(p)=Fhat(p^rho) rho.

This preserves the full ordinary-scalar image M, its intrinsic null fiber
M/sM and its Lorentz/SUSY actions. The constant normalization
115075344384000 is real and nonzero. No division by momentum is introduced.

The physical (44+84 | 128) isomorphism class is the one supplied by the
real physical gamma convention. Its unique EVEN image in the complex
null fiber is therefore preserved by rho. The image subbundle descends
to this compatible real structure. This uses the uniqueness of an actual
submodule proved earlier, not merely a real-valued character.

## 5. Explicit Fourier variant

If momentum is instead required to conjugate as minus the physical Fourier
momentum, define

    p^rhoF=-p^rho,       chi^rhoF=i J overline(chi).

The additional minus in the bilinear from p and the factor i² cancel, so
this is again an involution of the same Clifford family. It gives

    q^rhoF=-q,       A^rhoF=A,       s^rhoF=s.

Since Fhat depends on q only through q², it is still fixed. This variant
can exchange the two real nonzero null energy orbits. It is an explicitly
different real/Fourier convention and must not be conflated with pointwise
conjugation of physical real momentum. Both preserve the chosen image;
neither supplies an uncomputed physical field-normalization map.

## 6. Exact local dependencies and remaining finite controls

- [Pinned Majorana source snapshot](../results/h_spinor_1760_physical_join_v1/source_snapshot/eleven_dimensional_majorana.rs)
  fixes the five gamma indices and B_Maj overline(S)=S construction.
  SHA256 14ce0d232b5dcc71dee945dda69dd93ce22787267d3e8f3bad6ae17c3a15c782.
- [H1760MJ1 payload](../results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin)
  has SHA256 9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044.
  Use this frozen payload, not a drifted replacement recipe.
- [All-gamma anchor physical join](../results/constrained_scalar_hook31000_anchor_physical_v1/sealed_report.json)
  binds R, S, M, their inverses, all11264 gamma entries and the charge scale.
- [SQPGATE1/anchor bridge](../results/constrained_construction_fock256_join_v1/sealed_report.json)
  has seal755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014
  and binds H G H=A across all11264 gamma entries.
- [Actual primitive invariance proof](adynkra-11d-primitive-degree16-scalar-proof-20260913.md)
  binds its real integer vector, all simple-root annihilation checks and
  its actual Weyl-quantized normalization.
- [Mass-shell polynomial factor proof](adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md)
  gives the displayed real polynomial Fhat formula.

No missing high-dimensional primitive or real-form solve remains for the
analytic involution above. A tiny independent implementation receipt could
export K,J and M^-1 overline(M), check both involution squares and all gamma/
charge identities, and bind J=i H B_Maj H directly to the binary payload.
That would be a bounded convention replay, not a new physical construction.
No such new numerical receipt is claimed by this note.

Real descent does not repair the unchanged-graviton full-Q orbit obstruction,
produce explicit global equation matrices, control the origin, or prove an
off-shell decomposition of the scalar superfield.
