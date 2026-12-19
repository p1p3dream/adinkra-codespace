# Polynomial graviton descendant and complete Weyl parameter image

## Status

The final optimized queue completed at 09:09:42 UTC on September 12. Full memcheck, a
racecheck covering all custom kernels, and two ordinary replays passed.
Vendor cuBLAS kernels were not race-instrumented. The ordinary replays took
0.607 seconds total. Retrieval and source-integrity verification passed in
the twenty-two-suite local index. A profile of the same sealed binary also
reproduced the exact payload.

The result concerns a polynomial on-shell construction and its parameter
maps. It does not establish an off-shell supergravity formulation or finish
the scalar-source gauge resolution.

## 1. Local field and diffeomorphism identity

Start with a gamma-traceless two-form-spinor Y_ab and the polynomial
gravitino representative `psi_a=slash(p) p^c Y_ca`. For a supersymmetry
parameter epsilon, form

```
T_ab|cd = epsilon^T C Gamma_ab Y_cd + epsilon^T C Gamma_cd Y_ab,
Omega_ab|cd = 2 T_ab|cd + T_ac|bd - T_ad|bc.
```

T is antisymmetric in each pair and symmetric under pair exchange. Its
four-form antisymmetrization is removed by Omega/3. The Ricci contraction of
T vanishes because Gamma^a Y_ab=0. That last statement is also checked
directly on all projected two-form-spinor inputs: 6,814,720 spinor/charge/
tensor coefficient checks, all zero. Removing a four-form does not change
the Ricci trace. Consequently Omega is a Weyl tensor.

The field identity is

```
delta h_ab = -(1/3) p^c p^d Omega_ac|bd + p_a xi_b + p_b xi_a,
xi_a = epsilon^T C p^c Y_ca.
```

It holds at arbitrary momentum. Its proof uses
Gamma_b slash(p)=p_b+Gamma_b{}^d p_d; the scalar part is exactly the
diffeomorphism shown above. The four-form subtraction in Omega vanishes
under double momentum contraction. The remaining gamma-two-form part is
checked on all 13,176,900 formal quadratic coefficients. A wrong curvature
sign gives 12,045 nonzero residuals.

Thus the non-gauge representative is polynomial, transverse, and traceless.
At p^2=0 it satisfies the linearized Einstein equation. No momentum
denominator has been introduced.

## 2. Exact Weyl projector

On the 3,025-dimensional ordered antisymmetric-pair ambient space, first
symmetrize under pair exchange and remove the four-form antisymmetrization.
Call the resulting Riemann tensor R. The projector is

```
W_ab|cd = R_ab|cd
 - (eta_ac Ricci_bd - eta_ad Ricci_bc
    - eta_bc Ricci_ad + eta_bd Ricci_ac)/9
 + scalar(R) (eta_ac eta_bd - eta_ad eta_bc)/90.
```

All denominators, including the initial Young projection, are cleared by
540. The device verifies

```
P_540^2 = 540 P_540,
trace(P_540) = 617760 = 540*1144.
```

It also checks pair symmetry, every algebraic Bianchi row, and every Ricci
row on the full ambient input. Its image is exactly the Weyl space: all
outputs have those properties, and the formula is the identity on every
tensor already having them. The rank 1,144 is exact over characteristic
zero, not inferred from a few modular evaluations.

## 3. Constant right inverse onto the full Weyl space

For a Weyl tensor W, define a charge-indexed collection of parameters

```
Y_ab,alpha^beta = sum_(i<j) W_ab|ij (Gamma^ij C^-1)^beta_alpha.
```

Every such Y is gamma-traceless. Indeed Gamma^a Gamma^ij decomposes into a
gamma-three-form plus metric contractions. The gamma-three-form coefficient
vanishes by the algebraic Bianchi identity, and the metric terms vanish by
the Ricci condition. Multiplication by C^-1 on the right does not change
this conclusion.

Contracting the charge index in the second transformation uses

```
trace(Gamma_ab Gamma^ij) = -32 delta_(ab)^(ij)
```

for ordered pairs. All 55*55 such trace identities are checked on the pinned
gamma matrices. Pair symmetry then gives T(Y(W))=-64 W. Since W already
obeys the algebraic Bianchi identity,

```
Omega(Y(W)) = -192 W.
```

Therefore -1/192 times this construction is an explicit constant right
inverse of Omega. This is an analytic composition proof using the fully
checked Clifford trace and Weyl identities, not a claim that a huge dense
spinor map and its inverse were numerically multiplied.

Omega consequently covers all 1,144 Weyl parameters from the
32*1408=45,056-dimensional parameter space. Its constant kernel has dimension
43,912 and is the image of I-R Omega, where R is the displayed right inverse.
This is parameter-map completeness, not yet the full momentum-dependent
kernel of the scalar-source-to-physical map.

## 4. Exact GPU implementation and bounds

The 3,025-square projector is padded to 3,040. Its largest observed cleared
coefficient is 432. Before multiplication the implementation enforces the
conservative bound 1,024 and decomposes each integer coefficient as

```
A = L + 16 H.
A^2 = -15 L^2 + 16(L+H)^2 + 240 H^2.
```

All three products use int8 inputs and int32 accumulation through cuBLAS;
reconstruction is int64. The bounds |L|<=15, |H|<=64, and |L+H|<=79 ensure
every accumulation is below 3040*79^2, safely inside int32. There is no
floating-point rounding premise. An additional 4,096 int64 device dot
products agree with the reconstructed matrix. An identity-shift mutation
produces 32,725 nonzero idempotence residuals.

The supported int8/int32 type combination and alignment requirements are
documented in the [NVIDIA cuBLAS documentation](https://docs.nvidia.com/cuda/cublas/index.html#cublasgemmex).
An optimization profile is separate evidence about which kernels ran; the
API choice alone is not treated as proof of tensor-core utilization.

The subsequent profile selected the explicit
`cutlass_80_tensorop_i16832gemm_s8_64x64_64x6_tn_align16` kernel after changing
to a TN layout with a fused GPU split/transpose. Three products fell from
1.158 ms to 0.686 ms. The split kernel fell from 0.410 ms to 0.142 ms, and
parallel block reductions reduced independent-dot time from 0.546 ms to
0.203 ms. These are observed kernel durations, not end-to-end speedups or a
claim of sustained GPU saturation. The final source changes passed a fresh sanitizer/replay seal and the
resulting binary was profiled again. See `optimization_audit.json` in this
suite for the profile/source/binary/output integrity bindings.

## 5. Relationship to the scalar-source route

The first descendant map onto the full gamma-traceless parameter space has
already been certified. The constant right inverse above shows that the
next descendant reaches the entire Weyl parameter space, not merely a
44-dimensional image at one momentum.

Together the three-form, gravitino, and graviton steps now have polynomial
representatives and explicit field-level gauge corrections. This does not
automatically supply a polynomial matrix on the entire unconstrained scalar
superfield, nor does it finish descent through all scalar-source relations.
Those obligations must now take priority over adding more unrelated
projectors or parent inventories.

## Artifacts

- `cuda/scalar_graviton_polynomial_lift.cu`
- `scripts/run_scalar_graviton_polynomial_lift.py`
- `scripts/run_scalar_graviton_polynomial_lift.sh`
- `results/scalar_graviton_polynomial_lift_v1/report.json`

Payload `GRAVW114` stores the unpadded 3025-by-3025 cleared Weyl projector as
little-endian int16 coefficients in row-major order. The input gamma-traceless
projector is bound to the preceding gravitino certificate.
