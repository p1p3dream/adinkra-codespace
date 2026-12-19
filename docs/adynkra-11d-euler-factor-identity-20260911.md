# Shared Euler factor for the unextended 11D component laws

## Result and boundary

The CUDA calculation finds one rational coefficient set shared by all 32
supercharges. It verifies every one of the 104,857,600 entries of the fermionic
ordered-charge-pair identity on the 320-dimensional gauge quotient at
`p=(1,0,...,0)`. There are zero residuals. All 528 unordered bosonic closure
pairs also pass on the 175-dimensional bosonic gauge quotient.

This factors the known failure of off-shell closure through the
Rarita-Schwinger Euler equation. It does not add fields with a closed SUSY
algebra. In particular, repairing the old fermion-to-fermion block alone says
nothing yet about the new auxiliary blocks or their mixed closure equations.

## Conventions

The pinned physical Majorana basis has `Gamma_0^2=-1`, spatial squares `+1`,
and `bar(epsilon)=epsilon^T C`. The component laws use integer maps `BF` and
`six_FB=6 FB`, in the same normalization as the preceding null-closure replay.
At the stated momentum, canonical representatives have
`h_0a=A_0ab=psi_0=0`.

Define

```
D_ab = six_FB_a BF_b + six_FB_b BF_a - 12 (C Gamma^0)_ab I.
E_i(psi) = sum_(j != i) Gamma_i Gamma^0 Gamma_j psi_j, i,j=1,...,10.
Gamma.E = 9 Gamma^0 sum_j Gamma_j psi_j.
```

`D` is six times the ordinary fermionic closure defect. All form sums below
use increasing index tuples exactly once, not unrestricted ordered sums.
The code includes the Lorentz metric signs in lower-index Clifford words.

## Finite 26-parameter class

For the full vector-spinor Euler target `E = 320 + 32`, the Lorentz module
`S tensor E` contains one scalar, two copies of each form of degrees 1 through
5, and one copy of each traceless hook of dimensions
`65,429,1430,3003,4290`. Its dimension is

```
1 + 2*(11+55+165+330+462) + 65+429+1430+3003+4290 = 11264.
```

This follows by tensoring `S tensor S = sum_(p=0)^5 Lambda^p V` with `V`,
splitting wedge, contraction, and traceless hook, and dualizing `Lambda^6 V`.
Thus its equivariant endomorphism algebra has dimension
`1 + 5*2^2 + 5 = 26`.
This is a complete constant Lorentz-equivariant Euler-factor ansatz. It is
not a completeness theorem for derivative-dependent auxiliary constructions.

For a p-form X use the two injections

```
(L1_a X)_i = Gamma_i Gamma^B e_a X_B,
(L2_a X)_i = sum_(B contains i) (-1)^position(i,B) Gamma^(B without i) e_a X_B.
```

The corresponding Euler contractions are

```
(M1_b E)_B = bar(e_b) Gamma_B Gamma.E,
(M2_b E)_B = sum_j (-1)^j bar(e_b) Gamma_(B without B_j) E_(B_j).
```

Only L1/M1 exists for the scalar. For the hooks the code projects
`bar(e_b) Gamma_B E_i` to the traceless hook and injects with `Gamma^B e_a`.
The hook projector is stored with denominator `(p+1)(12-p)` cleared.
The chosen solution has zero hook coefficients, so those denominators do not
enter the final witness.

## Explicit witness

In `D_ab = sum c_ij (Li_a Mj_b + Li_b Mj_a) E`, one solution is:

| Form degree | Coefficient matrix, rows L1/L2, columns M1/M2 |
|---|---|
| 0 | `-25/6` |
| 1 | `[[-1/2,-7/2],[-7/2,0]]` |
| 2 | `[[-3/2,-7/2],[7/2,0]]` |
| 3 | `[[0,-1],[-1,3/2]]` |
| 4 | `[[0,0],[0,-3/2]]` |
| 5 | zero |
| All hooks | zero |

The sample matrix has rank 14 at three primes. This receipt alone supplies a sampled rank result. The separate canonical
14-parameter calculation and invariant-tensor bound now establish the exact
rank 14 and the 12-dimensional Fierz-presentation kernel; see
`adynkra-11d-canonical-euler-factor-worknote-20260911.md`. Free sampled
coordinates were set to zero, rationally reconstructed, and the resulting
single witness was verified against the entire matrix.

## Arithmetic and negative control

The matrix products use FP16 integer inputs and FP32 Tensor Core accumulation
with reduced-precision reduction disabled. These are exact integer products,
not floating-point tolerance tests: generated injection entries have absolute
value at most 1, contraction entries at most 84, and the largest recorded
symmetrized product bound is 366336, below `2^24`. Every partial sum is also
bounded by the absolute-product bound. The original component product is
bounded by `2*176*6*2`, also below `2^24`.

For each of the 26 candidate products, 32768 selected entries are separately
recomputed with int64 dot products. The original target product receives the
same independent sample check. The full verification checks integrality,
bounds, and the integer residual at every entry. Modular elimination and
rational reconstruction run on the GPU. CPU work is orchestration and I/O.

Changing the scalar coefficient by +1 creates 201600 nonzero residual entries.
This is a sensitivity control, not another successful identity.

## Extending the identity beyond the tested momentum

The displayed factors are constant covariant tensors. The underlying closure
defect and Euler operator are homogeneous linear polynomials in momentum.
Subject to the component laws and their gauge-equivariance, vanishing modulo
gauge at the timelike representative transports by Lorentz transformations
and nonzero rescaling to an open timelike cone. The gauge-invariant wedge of
`D - T E` with momentum is polynomial, so its vanishing on that open set
implies a polynomial identity at all momenta. At nonzero momentum, vanishing
of that wedge is equivalent to a pure-gauge vector-spinor remainder.

This is the reason a complete timelike matrix can establish a covariant
identity modulo gauge. A few unrelated momentum samples would not suffice.
The device receipt itself states only the exhaustive timelike check. The direct null replay now passes all 104,857,600 entries with the same
imported coefficients and no refitting. It uses the previously certified null
component maps and explicitly projects the factor output to canonical gauge.
Normal wall time was 0.36 seconds. Its full memory check and two-run receipt packaging also passed.

## What to do next

Use this witness to test auxiliary mixed-block compatibility. A proposed
factorization `D + 6(L_a M_b + L_b M_a)=0` must also satisfy the old-boson to
auxiliary and auxiliary to old-boson closure equations. Additional fermions,
modified old-field laws, or gauge structure may be needed. Do not call the
factorization an auxiliary completion before those blocks are supplied.

## Artifacts

- Source: `cuda/euler_factor_26.cu`.
- Runner: `scripts/run_euler_factor_26.py`.
- Receipts: `results/euler_factor_26_v1/`.
- Payload `EULER261`: uint32 sample indices[32768], int32 augmented sample
  matrix[32768,27], int64 cleared coefficients[26], int64 common denominator.
  Arrays are row-major and little-endian. Indices flatten
  `[charge_out,fermion_out,charge_in,fermion_in]`.
- Sanitizer scopes are recorded separately. Solver-only race instrumentation
  is not a claim that every kernel was race-instrumented.
