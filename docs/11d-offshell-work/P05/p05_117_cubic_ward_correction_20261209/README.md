# Standalone 117: the cubic reciprocal Gram is self-adjoint but not a fixed-charge Ward pairing

Over the same characteristic-zero splitting field, take the marked physical 256 of the reconstructed signed edge. Write the beta pairing as B(x,H y) in the common signed basis. On these endpoint representatives **no cubic coefficient satisfies both strict Ward and cubic reciprocity**. Reciprocity itself has a unique normalized Gram coefficient, expressible without the unsampled scalar a₃. Thus a missing scalar value is not the obstruction.

## Cubic equation

The retained signed transition coefficients from the [full cubic average](../p05_117_cubic_stf_average_20261209/README.md) have A₁=9I, A₂=(93/2)I, A₃=a₃I+(1/7)K. Here K=C₈−14I at the calibrated axis of physical square −2, K[6,9]=−2, tr(K)=0 and tr(K²)/256=7. The [character inventory](../p05_117_third_normal_discriminator_20261209/character/README.md) admits precisely one such STF direction. The conjugate marked seed and dual, the common positive geometric normal and the [opposite transport](../p05_117_opposite_second_normal_transport_20261209/README.md) identify the two signed coefficients before taking the graded adjoint; grade four is sharp-even. This is linear opposite duality, not Hermitian conjugation.

With the alpha Gram held fixed, H is the normalized opposite product. The two cross terms in its cubic coefficient sum to 2(9)(93/2)I=837I. Therefore through cubic order,

    H = (1+18δ+174δ²)I + δ³[(2a₃+837)I + (2/7)K]  mod δ⁴.

The beta Gram **adds** B(·,(2/7)K·) at cubic order. Its normalized (6,9) entry is −4/7, so subtracting beta from the pulled-back alpha form cancels the observed defect, not doubles it. The scalar coefficient is fixed by a₃, not freely numerically identified; this identity holds for every a₃. In particular a trace-only read could not affect the answer below.

## Why this cannot also obey strict Ward

Use the [signed physical Ward form](../p05_117_onshell_complex_20261209/response/README.md) with the *same physical label* at the two momentum signs. The paired curve producer gives P(g⁻¹Ug)g⁻¹v=−i PUv; its relative deck phase is already part of the opposite Ward identity. At an endpoint the defect of the even Gram multiplier H is proportional to B(x,[H,q₋]y) with the common graded sign. The coefficients of H up to degree two are scalar, so the order-three condition is [H₃,q₋(0)]=0. It is not strict intertwining of a raw edge matrix between two unrelated labels: that equation has a divided homotopy. See [signed source trace](ward-trace/ward.md).

The sixteen null active generators act by the eight creator/annihilator pairs on one simple. An operator commuting with them preserves the common annihilator vacuum line, and commuting with every creator then fixes it to the same scalar on every exterior basis vector. In particular no nonzero K component can commute. Directly, for the low creator Q₀ (native active label 16), [(2/7)K,Q₀][1,0]=−2/7. The independent opposite bilinear Ward test at shift zero, on masks 254 and 0, gives +2/7. Scalar adjustments commute with Q₀ and cannot change either witness. On the literal null fibre δ³ vanishes; the obstruction concerns extension of the physical pairing in this normal frame, not failure of the original fibre pairing.

## Exact checks and handoff

* [Native check](check.log): lifted all 28 dual transverse Clifford-plane contributions in the low-creator frame. The 256-by-256 cubic equation was checked identically in a₃. K has 592 nonzero entries, including 384 off the diagonal. All 131072 graded-adjoint comparisons pass for the two parity shifts. A zero, sign-reversed, or half-sized STF correction fails on all 592 affected entries.
* [Independent check](independent/check.log): constructed the pure four-form from the commutator bivectors and evaluated its 24 signed Clifford orderings. The independently exported 64K sparse matrix agrees entry for entry with the native Casimir. [The STF correction](independent/correction.tsv) and [the corresponding signed bilinear entries](independent/correction.tsv.Bgram.tsv) are supplied explicitly.
* Every active label has 272 nonzero Ward-commutator entries, 4352 in total. [Divided coefficients](divided-commutator.tsv) give the normalized [2K/7,q] for an arity-one homotopy investigation: a defect δ³[2K/7,q] divides by the minimal differential δI to order δ², up to the chosen suspension/odd Ward sign. This is not a construction of a cyclic homotopy package. Simultaneously conjugating the charges by a new frame is not a solution with the archived charges held fixed.

The prior 2430 physical seed/forward split controls were consumed by digest, not repeated. No scalar sextic measurement or lower-order physical, bracket, rank, or kinetic tests were run. The 256 nonzero-null states, 583 ordinary-origin cohomology and 329273 matched-image defect remain separate. The ordinary +2 component versus −4 raw coefficient remains unchanged. No global action or universal no-action theorem follows.

From this directory, verify inputs and outputs with `shasum -a 256 -c INPUTS.sha256` and `shasum -a 256 -c PACKAGE.sha256`. Source pins in ward-trace/INPUTS.sha256 are relative to the repository root.
