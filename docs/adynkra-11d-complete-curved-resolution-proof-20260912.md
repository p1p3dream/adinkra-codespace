# Finite curved supersymmetry action on the physical resolution

## Status and scope

Status: validated

All required cubic and quartic maps have passed ordinary exact coefficient
checks, including their terminal residuals, full memory checking,
synchronization checking, and four-mode replay. All 60 stage receipts,
source/executable bindings and coefficient payloads were verified locally
after completion. The argument below must be used together with the
combined certificate and its retrieval audit; this document alone is not
an assertion that those final packaging steps succeeded.

The object is the fixed direct sum of finite free resolutions over
`T = k[p_0,...,p_10]` of the **on-shell** physical module
`M = M_G + M_F + M_W`, in characteristic zero. Its generator weights,
source projectors, differentials, physical supercharges and engineering
grading are those of the existing 83-suite checkpoint.

The proposed certified statement is the explicit polynomial identity

    D = d + A1 + A2 + A3 + A4,
    D^2 = w(xi,p) I,

where the 32 charge variables xi commute and w is the established scalar
translation bilinear. No momentum inverse is used. The construction does
not change `H_0 = M` into an off-shell module, supply physical auxiliary
fields, split the unconstrained scalar superfield, or prove unrestricted
irreducibility.

## 1. Existing lower-order input

The finite resolutions have lengths 7, 9 and 9. Their actual projected
differentials satisfy `d^2 = 0`. All four A1 blocks are exported and obey
the chain-map equation. All 32 allowed A2 positions are exported, with
complete quadratic closure including the terminal positions.

Use the total-parity convention of the
[finite homotopy bound](adynkra-11d-finite-supersymmetry-homotopy-bound-20260912.md):

    A1_i = (-1)^i q_i,   A2_i = H_i,
    A3_i = (-1)^i T_i,   A4_i = Z_i.

Every summand of D has odd total parity. Its coefficients are T-linear
matrix operators, so the scalar w is central.

## 2. Actual cubic equations

The F-to-G family has six constant maps `T_i: F_i -> G_(i+2)` and a
terminal equation at i = 6:

    d_G T_i - T_(i-1) d_F
      = q_FG,i+1 H_FF,i - H_GG,i q_FG,i - H_WG,i q_FW,i.

Its full coefficient, projection, sanitizer and replay certificate is
already included in suite 82.

The new W-to-F family has eight constant maps `T_i: W_i -> F_(i+2)` and
a terminal equation at i = 8:

    d_F T_i - T_(i-1) d_W
      = q_WF,i+1 H_WW,i + q_GF,i+1 H_WG,i - H_FF,i q_WF,i.

Each new map is constructed using the target's constant-degree inverse,
then checked against the actual differential on every coefficient in the
complete reduced charge basis. A terminal residual must be identically
zero. A favorable momentum evaluation is not substituted for an identity.

The cubic reconstruction in suite 81 fixes all 187 charge orbits and the
exact row/column spinor transport, including the charge-conjugation shift
for W-to-F coefficients. Its covariance hypotheses are joined to these
actual products, not inferred from unsigned representation counts.

## 3. Actual quartic equations

There are five constant maps `Z_i: W_i -> G_(i+3)`, i = 0,...,4.
The complete i = 5 residual is terminal. Their equations are

    d_G Z_i + Z_(i-1) d_W = -(
        q_FG,i+2 T_WF,i + T_FG,i q_WF,i
        + H_GG,i+1 H_WG,i + H_WG,i+1 H_WW,i).

All four products have positive signs inside the parentheses. In
particular, the two A1/A3 signs cancel in each composition.

For a residual component with target form mask J, source Weyl mask M,
and momentum axis a, the quartic character is `K = J xor M xor {a}`.
For the constant output it is `K = J xor M`. Suite 83 supplies the full
signed quartic reconstruction with every stabilizer condition checked.
There are 104,720 allowed character/orbit pairs, with 51 or 187 allowed
coordinates per character. Padding to 187 is storage, not an assertion
that forbidden coordinates are independent.

The linear-times-cubic products remove each distinct linear charge index
from the ordinary quartic monomial and use the certified cubic transport
on the remaining triple. The quadratic-times-quadratic products use

    [quartic monomial] (xi^t C S_P xi)(xi^t C S_(K xor P) xi).

The weight implementation checks this convolution independently against
the ordered matrix expansion over distinct permutations. Repeated charge
indices receive no spurious factorial. All 214,466,560 required weights
were checked; their magnitude is at most 8 and sparse support at most 96.

The low and high constant Koszul inverses have divisors `i+10` and `i+7`.
Only existing form sectors are used. Every resulting map is checked by
applying the actual G differential. The terminal check constructs the
actual residual and requires every coefficient to vanish.

## 4. Source projectors and covariance

The new maps factor through the actual minimal Weyl source projectors.
At the bottom each residual term already factors through the source
projector. If `d T = R`, `R P = R`, and d is injective on the constant
target space, then `d(TP-T) = 0`, hence `TP = T`. Apply this inductively,
including the preceding-map term. The same argument applies to Z.

Consequently the preceding-map composition can use ambient Weyl deletion:
the omitted target projector of that differential is already absorbed by
the preceding map. This is a proved factorization, not an untested
replacement of a projected differential.

The lower maps and residuals are Lorentz-equivariant. A constant lift
into a constant-injective target is unique. Applying a Lorentz
transformation to its defining equation therefore gives the same lift.
Thus covariance of the new maps follows from covariance of the joined
input operators and uniqueness, not from asserting that an arbitrary
finite-subgroup invariant tensor is Lorentz-equivariant.

## 5. The other residual blocks vanish by a finite deduction

Put `E = D^2 - w I` and let R_n be its charge-degree-n part. Associativity
and centrality give the exact identity

    D E - E D = D(D^2-w)-(D^2-w)D = 0.

When all lower R_j vanish, its degree-n part is

    d R_n - R_n d = 0.

For a constant residual block, start at source level zero. There is no
preceding-source term, so `d R_n,0 = 0`. If the target differential is
injective on constant vectors, then `R_n,0 = 0`. Induct on the source
level. This argument applies to the projected minimal spaces.

The complete residual inventory is:

| Order | Direct momentum-linear blocks | Constant blocks deduced |
| --- | --- | --- |
| 3 | F-to-G: 7; W-to-F: 9 | G-to-F: 8; F-to-W: 9 |
| 4 | W-to-G: 6 | G-to-G: 6; F-to-F: 8; W-to-W: 8 |
| 5 | None | F-to-G: 5; W-to-F: 7 |
| 6 | None | W-to-G: 4 |

Counts include terminal residuals. The totals are 33, 28, 12 and 4,
matching the complete sealed grading inventory. Orders at least seven
have no allowed residual coefficient space.

The required injectivity is already supplied by actual operator identities:

* G targets start at G2: the separate low/high Koszul constant inverses.
* F1 and F2: the two complete recovery-polynomial identities in section 4
  of the [finite fermion resolution](adynkra-11d-fermion-finite-gauge-resolution-20260912.md).
  Later F targets use the ordinary contraction identity.
* W targets start at W1: `I_r P_r E_p d_r = I` on the entire projected
  source in the [constant Weyl inverse certificate](adynkra-11d-weyl-constant-lifting-inverses-20260912.md).

The proof order is important: equations through order two imply the
constant order-three blocks vanish; the actual A3 equations then give
all R3 = 0. This forces the constant order-four blocks to vanish; the
actual A4 equations give all R4 = 0. Finally deduce R5 = 0 and R6 = 0.
No extrapolation from several zero kernels, or unprojected exceptional
injectivity assumption, enters this argument.

The final receipt must label the constant residuals as **algebraically
deduced**, not claim that quintic and sextic coefficient arrays were
materialized. The small deduction checker records complete inventory
coverage and the associative central-curvature identity; it must be bound
to the lower-equation and inverse certificates to close the proof.

## 6. Arithmetic, replay, and combined validation

All coefficient arithmetic, common denominators, normalization and
residual checks run on the GPU. Exact bounded integer products use either
FP64 within a proved `2^53` absolute-sum bound, signed 15-bit limbs, or
signed base-128 INT8 products with bounded INT32 accumulation and checked
INT64 reconstruction. A bound violation fails the run. No floating
tolerance, numerical rank threshold or modular probability is used.

Source chunks retain their rational denominators; they are not independent
chains. Output widths are range-checked. Host work consists of compilation,
launches, serialization, file transfer, hashing and process supervision.
This is not a zero-CPU or continuous-utilization claim.

The final combined seal must bind the 83-suite input
checkpoint, all new source dependencies and executables, complete
memcheck/synccheck logs, identical four-mode coefficient payloads, the
quartic weights, and the finite deduction receipt. An integrity audit is
not independent mathematical peer review.

Raw producer reports retain their original prototype labels. Their eventual
promotion is provided by the combined validation receipt, not by rewriting
historical report contents. The older 64-column cubic level 1 output must
be joined to the validated 32-column output by full rational coefficient
equality on the GPU; chunk-denominator differences preclude a simple
whole-file hash comparison for that stage.

### Additional bounded component-level cross-check

A separate check restores all 32 spinor components at four explicit charge
vectors and directly contracts the original component maps. Its middle
Weyl sum uses the actual sparse field columns, not the grouped-word
contraction used by the producer. It does not use the quartic convolution
weights. Across eight source columns, all 517 residual target coordinates
and all eleven momentum coefficients, 181,984 checks pass. Reversing the
first cubic product's sign is detected in 35,632 of these checks.

Full memcheck and synccheck report zero errors for this bounded test, and
all four reports agree exactly. This adds an independent contraction path
and noncanonical charge evaluations. It does not replace the complete
coefficient checks or establish completeness by point sampling.
