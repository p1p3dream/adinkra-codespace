# Generic component quotient and 32-charge size gate

Date: 2026-10-28. Status: bounded analytic audit, not P03 acceptance or an irreducibility theorem.

## Exact formal gauge rank

Use the P00 internal convention over `Q[p0,...,p10]`, before any Fourier phase or paper-field rescaling:

```text
K_h(xi)_ab       = p_a xi_b + p_b xi_a
K_A(Lambda)_abc  = p_a Lambda_bc - p_b Lambda_ac + p_c Lambda_ab
K_psi(epsilon)_a = p_a epsilon
```

The basis dimensions are `66+165` bosons, `11*32` fermions and `11+55+32` gauge parameters. The independent script `scripts/offshell11/certify_generic_gauge_rank.py` generates the full sparse formal `583 x 98` coefficient matrix, checks its 88 nonzero entries at `p=e0` against a diagonal 88-pivot submatrix with determinant 2, and verifies all 1,650 entries of ten polynomial three-form zero compositions. Flipping the middle sign of the three-form gauge differential produces a nonzero control residual. Its deterministic receipt is `generic-gauge-rank.json`; no historical producer or GPU job was run.

The upper bound is not inferred from one evaluation. For each `i=1,...,10`, `Lambda=p wedge e_i` lies in the kernel of `K_A` because `p wedge p wedge e_i=0`. These ten columns are independent over `Q(p)` when `p0` is nonzero: the `Lambda_0i` components give a diagonal `p0` minor. Therefore `rank K_A <= 55-10=45` generically. The evaluated 45-pivot minor gives the reverse inequality. The metric and gravitino blocks have 11 and 32 pivots, respectively, and cannot exceed their domain dimensions. Thus the **generic formal field-level** gauge rank is `11+45+32=88`, and the quotient dimensions are `175|320`, total 495. The three-form gauge-for-gauge kernel is included rather than mistaken for a missing field gauge direction.

The original receipt uses the `p0` chart of the fraction field. `gauge-rank-strata.md` extends its pivot argument to every chart `p_j != 0`: each has an explicit `+/- 2 p_j^88` minor and ten independent three-form gauge-for-gauge directions. Thus the field-level gauge rank is 88 at **every nonzero momentum**, including nonzero null momentum, and zero at the origin. This is a separate elementary rank proof, not a transfer of physical null cohomology or a claim that a globally free quotient extends through `p=0`. At `p=e0` the momentum is non-null for signature `(-,+,...,+)`.

## Conditional strict off-shell obstruction

Suppose all 32 odd supercharges descend to a finite-dimensional complexified generic fiber `V=V_B direct_sum V_F` of the gauge quotient and satisfy the strict algebra

```text
{Q_alpha,Q_beta} = 2 B_alpha_beta(p) identity_V
```

without Euler-equation terms. The pinned Majorana/Clifford payload has invertible charge matrix `C` and `slash(p)^2=p^2 identity_32`, so `B(p)=C slash(p)` is nondegenerate whenever `p^2` is nonzero. After extending the fraction field to an algebraic closure, the generated algebra is the nondegenerate complex Clifford algebra `Cl_32 = Mat_65536`. Every finite module has total dimension divisible by 65,536. An invertible odd Clifford generator identifies `V_B` and `V_F`, so each dimension is divisible by 32,768. The actual formal quotient `175|320` fails even parity balance and is far below the minimum. Hence **that unextended gauge quotient cannot carry strict 32-charge off-shell closure** under the stated descent and finite-fiber assumptions.

This is a necessary size gate, not a universal nonexistence result. It does not rule out an enlarged auxiliary/gauge module, a derived or constrained presentation with different generic cohomology, an infinite tower, nonlocal operations, a partial charge subset, or on-shell closure. In particular, a map that closes only after quotienting by Euler equations does not satisfy the hypothesis. The argument does not assert that the current `Q` already descends to the gauge quotient; that must be checked rather than silently presumed.

There is now a separate, much smaller witness for the **frozen old transformation laws**, recorded in `frozen-q-nongauge-witness.md`. One exact fermion closure residual at charge pair `(0,0)` and `p=e0` has value `-12` in a vector row where the gauge image must vanish. The necessary polynomial wedge `p0 R_1-p1 R_0` is therefore nonzero, excluding a gauge factorization even over the generic momentum fraction field for that fixed residual. This is not the Clifford-size argument and does not exclude changing the laws, adding auxiliaries or enlarging gauge relations.

For a proposed **finite strict** enlargement that retains all `175|320` original generic gauge classes as independent classes, the first allowed Clifford size requires at least `32,768-175=32,593` additional bosonic and `32,768-320=32,448` additional fermionic generic classes, a total of `65,041` new effective classes. These are quotient dimensions, not raw auxiliary-field counts: new gauge maps or constraints can remove some added fields, and a construction that does not retain the original quotient as an embedded subquotient need not obey this subtraction. The magnitude argues against mistaking a small auxiliary ansatz for a complete 32-charge finite solution, but it is not a no-go for other categories.

The familiar null physical fiber is a different category: the translation bilinear has rank 16, and after the appropriate equations and gauge quotient the 128|128 module realizes the active 16-generator algebra. This does not contradict the non-null 32-charge bound. `clifford-size-controls.json`, regenerated by `scripts/offshell11/certify_clifford_size.py`, gives independent exact algebraic controls at 4, 16 and 32 nondegenerate charges. Jordan-Wigner Pauli labels pass all ordered anticommutation checks and have full binary rank. Distinct Clifford words therefore map to all trace-orthogonal Pauli labels, proving `Cl_(2m)(C)=Mat_(2^m)(C)` by dimension without allocating giant matrices. The minimal graded blocks are `2|2`, `128|128` and `32768|32768`, respectively. The 16-charge control is algebraic; it does not by itself verify the null physical quotient or force the radical charges to act trivially.

`translation-bilinear-rank.json`, regenerated by `scripts/offshell11/certify_translation_bilinear.py`, separately checks all 3,872 Clifford-vector actions, charge-matrix orthogonality, and symmetry of all eleven `C Gamma^a` matrices in the pinned internal basis. Exact rational elimination gives rank 32 at `p=e0` and rank 16 at `p=e0+e1`; a deliberately non-null `(1,2,0,...)` control has rank 32. The null rank also has a basis-independent proof in that convention: with `A=Gamma^0+Gamma^1` and `D=Gamma^0-Gamma^1`, `A^2=0` and `AD+DA=-4I`. Thus `im A` is contained in `ker A`, while every vector `v` in `ker A` equals `-ADv/4` and lies in `im A`. Both have dimension 16. More generally, for every nonzero null `p`, nondegeneracy of the Minkowski form supplies a `q` with `p.q` nonzero, and the same `A=slash(p)`, `D=slash(q)` argument gives rank 16. This certifies the translation-bilinear rank, not the physical quotient or any off-shell closure.

## Route and theorem boundary

| Route or existing theorem | Category actually tested | Consequence for the present target |
| --- | --- | --- |
| Original component gauge quotient | Finite generic field-level quotient of `231|352` potentials by the declared 98 gauge parameters | Exact `175|320` rank certificate excludes strict full-32 closure on this unextended quotient. The Euler-valued historical defect is consistent with that obstruction. |
| Enlarged component auxiliary system | Finite local field/gauge or constrained quotient, still to be presented | Remains open. Its **new** generic quotient must meet the Clifford count if strict 32-charge descent and closure hold. The original 495 dimensions are not a universal lower bound on every presentation. |
| Unrestricted scalar local projector theorem | Even polynomial-local supersymmetry-commuting idempotents on the whole scalar superfield | Excludes a direct local splitting of that ambient module, but proves indecomposability, not simplicity, and does not exclude a constrained subquotient. See `docs/adynkra-11d-local-versus-rational-splitting-20260911.md`. |
| Finite unconstrained-superfield resolution theorem | Thick category generated by ordinary unconstrained superfields under finite sums, cones and summands | Excludes the specified canonical multiplet from that category. It does not cover arbitrary constrained kernels/quotients, infinite towers or finite-component auxiliaries. See `docs/adynkra-11d-finite-unconstrained-resolution-obstruction-20260912.md`. |
| Direct scalar generic simple-embedding obstruction | Actual submodule of one ordinary scalar, with a specified undressed graviton and generic little-group simplicity | Excludes its 13-parameter direct-embedding class, not gauge quotients or all parent constructions. See `docs/adynkra-11d-direct-scalar-generic-irreducibility-obstruction-20260913.md`. |
| Physical null selector and 320 geometry | On-shell null-cone selector; separate proposed physical `F` and `K` maps | Neither supplies an off-shell finite generic quotient. The complete physical three-form `F` and target gauge `K` are not yet bound, per `SOURCE_INVENTORY.md`. |
| Four-charge partial-off-shell construction | Only four manifest supercharges | Valid positive-control target with minimum nondegenerate Clifford size 4, not a full-32 solution. |
| Derived or pure-spinor presentation | Complex or homotopy category unless strict field quotient is separately produced | Useful organization, but ghosts and resolution terms cannot be counted as ordinary auxiliary fields by label alone. |

The fastest mathematical screen for each new finite candidate is therefore: specify the quotient and charge descent, certify its generic dimension and support, apply the Clifford bound, then attack the actual Euler defect. Representation inventories alone do not pass the charge-descent or closure gates.

## What remains for P03

1. Bind the proposed candidate families, their field and gauge presentations, and whether every `Q` descends.
2. Compute certified generic ranks for each family, not only the original component quotient.
3. Distinguish the finite quotient from complexes, constrained quotients, partial-charge systems and infinite towers in each proposal.
4. Audit the existing scalar-superfield support results against those exact categories.
5. Independently review the generic rank receipt and the Clifford normalization after P00 source conversion is complete. The current Clifford evidence binds the internal payload, not the full printed-paper adapter.
