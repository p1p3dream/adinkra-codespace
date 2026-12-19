# Polynomial component-to-curvature supersymmetry map

## Status and result

The GPU queue completed successfully at 08:45:19 UTC on September 12.
Full memcheck, full executable racecheck, and two ordinary exact replays
passed. The ordinary replays took 0.389 seconds in total. Retrieval and local
index verification subsequently passed.

The result is the polynomial identity

```
F Q_field = Q_curvature F
```

for the field transformations specified below, at arbitrary momentum.
No mass-shell restriction, division by p, or favorable momentum sample is
used to prove this chain identity. This is not off-shell supersymmetry
closure: the commutator of consecutive supercharges remains a different
calculation. It also does not complete the scalar source comparison.

## 1. Conventions and pinned curvature map

Use the real coefficient convention of the joined physical supercharges,
with the common fermion-from-boson denominator cleared by six. Gamma
matrices with displayed upper vector indices use the mostly-plus metric;
Gamma_m has its vector index lowered. Spinor and charge indices below are
suppressed. The matrices multiplying fermions are C Gamma, while matrices
mapping the supersymmetry parameter to a fermion are Gamma.

The component curvature map is the existing 583-to-5115 map:

```
R_ab|cd = p_a p_c h_bd - p_a p_d h_bc
          - p_b p_c h_ad + p_b p_d h_ac,
G = p wedge A,
C_ab = p_a psi_b - p_b psi_a.
```

The Riemann output uses all 55 by 55 ordered antisymmetric-pair coordinates,
not a projected 1210-coordinate irreducible basis. Exterior products use
ordinary unnormalized component sums. The pinned curvature implementation is
`src/eleven_dimensional_free_complex.rs`, SHA-256
`fdbe27f7dc5af3927d0b617430a573aece45d5c1a598728f119f070ffd9d2b94`.

## 2. Field transformations

The bosonic transformations are

```
Q h_ab = (C Gamma_b) psi_a + (C Gamma_a) psi_b,
Q A_abc = -(C Gamma_ab) psi_c + (C Gamma_ac) psi_b
           - (C Gamma_bc) psi_a.
```

For an ordered four-index set I=(i_0,i_1,i_2,i_3), put

```
T_m,I = Gamma_m Gamma^I
        - 3 sum_(r=0..3) (-1)^r delta_(m,i_r) Gamma^(I without i_r).
```

The gravitino transformation is

```
6 Q psi_m = -3 sum_(c<d) Gamma^cd (p_c h_md - p_d h_mc)
             + sum_I T_m,I G_I.
```

This normalization is independently joined to the old null quotient
transformation on all 32 charges, all 320 fermion quotient coordinates, and
all 175 boson quotient coordinates: 1,792,000 entries with zero residual.
Changing the contraction coefficient in T from three to two produces 6,912
nonzero join residuals. The h and A transformations use the same formal
coefficients as the pinned component functions `defect::bh` and `defect::ba`.

The tensor T is exported as signed-permutation columns, indexed by
`[m, I, alpha]`, with each entry `(output_spinor, coefficient)`. This is a
compact exact operator description, not a dense multi-million-entry table.

## 3. Induced curvature transformations

Direct differentiation gives

```
Q R_ab|cd = (p_c C Gamma_d - p_d C Gamma_c) C_ab
             + (p_a C Gamma_b - p_b C Gamma_a) C_cd,

Q G = -(C Gamma_(2)) wedge C_(2),

6 Q C_ab = -3 sum_(c<d) Gamma^cd R_ab|cd
             + sum_I (p_a T_b,I - p_b T_a,I) G_I.
```

The symbol C_ab on the right is the gravitino curl; C immediately preceding
a gamma matrix is charge conjugation. These roles are distinguished by
indices. In the four-form equation the exterior product contains six terms.
For example its abcd component is minus

```
(C Gamma_ab) C_cd - (C Gamma_ac) C_bd + (C Gamma_ad) C_bc
 + (C Gamma_bc) C_ad - (C Gamma_bd) C_ac + (C Gamma_cd) C_ab.
```

All entries of Q_curvature are constant or linear in p. The formulas are
Lorentz-covariant tensor contractions with the pinned gamma intertwiners.

## 4. Why the coefficient tests are complete

The test treats Clifford coefficients as independent formal symbols. This
is stronger than testing a finite collection of numerical spinor matrix
entries: an identity holding for independent symbols continues to hold
after their substitution by the pinned Clifford matrices. No assertion of
linear independence of those numerical matrices is required.

The complete coefficient domains are:

| Block | Formal coefficient coverage |
| --- | --- |
| psi to R | 3025 R rows, 11 gamma-vector symbols, 11 input vector slots, all 66 quadratic p monomials |
| psi to G | 330 G rows, 55 gamma-two-form symbols, 11 input vector slots, all 11 linear p monomials |
| h to C | 55 curl pairs, 55 gamma-two-form symbols, 66 symmetric h inputs, all 66 quadratic p monomials |
| A to gravitino flux | 330 four-form rows, 165 A inputs, all 11 linear p monomials |

The last block independently checks that inserting a derivative index into
an A component agrees with the four-term exterior derivative formula. Since
T is independent of p, applying the curl to this verified expression gives
the displayed flux contribution to Q C with no additional operator identity.
The gravitino normalization join separately binds T to the pinned laws.

All four residual counts are zero. The four structural negative controls
give 12,100; 660; 12,045; and 1,320 nonzero residuals. No modular rank inference
is involved in this suite. Coefficient arithmetic and joins run on the GPU;
the CPU performs compilation, launch orchestration, hashing, and output I/O.

## 5. What follows and what does not

- Curvatures of gauge-equivalent fields transform identically, because
  F Q K = Q_curvature F K = 0 using the existing FK identity.
- Bianchi relations are preserved on the image of F, because the existing
  Bianchi operator annihilates F. This does not claim preservation on an
  arbitrarily enlarged ambient curvature space without its image relations.
- No inverse momentum factor is needed for the induced curvature action.
- Off-shell closure does not follow. Neither does preservation of the Euler
  equations merely from the chain identity.
- The constrained scalar-source comparison still needs descent through its
  source relations and a complete local gauge presentation.

## 6. Next bounded argument: the physical module on the null cone

There is a proof route using the existing fixed-null physical closure and
covariance certificates rather than another huge unrestricted solve. The
new component formulas are Lorentz-covariant. Their null quotient agrees
with the pinned laws. Transport over each connected nonzero null orbit can
therefore establish equation preservation and closure on the physical
curvature bundle, provided the joins and the physical Euler/gauge
identification are all bound explicitly.

That argument is not yet being used here as a certificate of a full affine
module presentation. It must distinguish a bundle on the punctured null
cone, a polynomial map on a constrained submodule, and a polynomial matrix
on the entire unconstrained scalar field. These are different locality and
extension questions, especially at p=0.

## Artifacts

- `cuda/physical_curvature_chain_map.cu`
- `scripts/run_physical_curvature_chain_map.py`
- `scripts/run_physical_curvature_chain_map.sh`
- `results/physical_curvature_chain_map_v1/report.json`

Payload magic is `CURVCH01`, followed by 11*330*32 pairs of little-endian
int32 output-spinor indices and coefficients for T. Reports and payloads
must agree across normal, replay, memcheck, and full racecheck executions.
