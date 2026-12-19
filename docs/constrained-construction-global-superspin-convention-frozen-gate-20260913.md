# Global superspin selector convention gate

This gate fixes the repository convention for the covariant massless
super-Pauli-Lubanski constraint. It is a new result and does not modify any
earlier seal.

## Algebra and normalization

Use the exact 32 by 32 gamma payload and charge matrix. Pass from its split
null basis to the orthogonal split basis

    H_0=G_0,
    H_i=G_i+G_(i+5),
    H_(i+5)=G_i-G_(i+5),             1<=i<=5,

with diagonal metric `eta=(+,+,+,+,+,+,-,-,-,-,-)`. Put

    L_a=eta_aa H_a,
    Sigma_ab=(1/4)[L_a,L_b],
    B_source(p)=H(p)C,
    {Q_i,Q_j}=-2 B_source(p)_ij,
    [J_ab,Q_i]=(Sigma_ab)_i^j Q_j.

For distinct ordered indices `a<b<c`, define

    Gamma_abc=L_a L_b L_c,
    S_abc=(Gamma_abc C)_ij Q_i Q_j,
    W_abc=p_[a J_bc]
         =(p_a J_bc+p_b J_ca+p_c J_ab)/3.

The repository-specific selector is

    Delta_abc=W_abc+(1/48)S_abc.

The plus sign differs from references that use the opposite sign in the
supercharge anticommutator. No factor may be copied between conventions.

## Exact covariance identity

The producer must verify all 11 basis momenta, all 165 three-form components,
and all 1,024 spinor matrix entries of the integer-scaled identity

    12[Delta_abc,Q]
      = H(p)^T Gamma_abc Q,

equivalently

    p_a[L_b,L_c]+p_b[L_c,L_a]+p_c[L_a,L_b]
      -(Gamma_abc C)(H(p)C)
      = H(p)^T Gamma_abc.

Thus `Delta=0` is stable under supersymmetry once `H(p)Q=0`. The producer
must also reject the opposite sign and verify the full Clifford and charge
symmetry premises.

## Null-frame component completeness

At `p=H_1+H_6=2G_1`, the momentum covector has components
`p_1=1`, `p_6=-1`. Exterior multiplication by this nonzero covector maps
`Lambda^2 V` to `Lambda^3 V`. The producer verifies a 45 by 45 unit pivot
minor using bivectors with neither index equal to 1 and triples containing
1. It also verifies the ten independent kernel vectors `p wedge e_d`.
Hence the rank is exactly 45 and no component family is missing.

After quotienting by the ten-dimensional wedge kernel and imposing the slash
constraint, these 45 equations are the 36 corrected transverse Spin9
generators and the nine null rotations. The bilinear term is precisely the
inner correction fixed by the commutator identity. This component
identification is analytic; the GPU gate certifies its coefficient, signs,
and rank boundary.

## Execution and scope

Bind the gamma payload, the charge-dual seal and payload, the regular cyclic
bridge seal, this gate, its proof note, source, and runner. Compile for the
RTX 4090 with `-O3 -lineinfo -std=c++17 -arch=sm_89`. Require memcheck,
synccheck, normal, and byte-identical replay under the shared GPU lock.

Passing this gate fixes a global polynomial equation family. It does not by
itself compute its joint kernel on the actual constrained image, prove an
off-shell decomposition, construct a gauge resolution, or derive nonlinear
Einstein equations.
