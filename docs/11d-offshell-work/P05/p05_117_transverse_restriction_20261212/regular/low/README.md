# Where the wave sits in a transverse charge splitting

**Decision.** Keep the 32 graded charges, equation arrow and the corrected GL4 of the archived extreme-label stabilizer, not all of Spin(9). For the [transverse single117 pair](../../README.md) over the pinned characteristic-zero normal DVR R, proper nonzero saturated invariant subpairs exist. In this sense the pair is reducible. It is nevertheless [indecomposable](../README.md). In 36 explicit unordered complementary generic splittings, **both** matched intersections have invertible equations. All 256 simple normal factors of the parent are then accounted for by the discrepancy between the two lattices of sums, not by either summand. A split here means a generic decomposition, not an integral direct sum.

## The subobjects, before any rank test

Let K=Frac(R), with uniformizer δ in R. Write E' → S' for D on the transverse intersections, V for the generic field, and W=coker D. Use the ordinary class map ρ of [the selected test](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md). It identifies W with the ordinary active simple: the original selected cokernel has this identification and the transverse cokernel injects into it with equal dimension 256.

Use the [signed Clifford bank](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/CLIFFORD-CLOSURE.md). After active reduction at reference δ=1 the marked equation v is an odd-count perfect tensor between the even-mask radical chirality X and the single transverse multiplicity N. Both have dimension 128. Here N is the image of the matched tensor map X* → N, one graph, not the sum of the two sheets. Even radical words give all (A ⊗ 1)v for A in End(X); odd words change count parity. Thus the odd-count part of this orbit is exactly the indicated matrix space.

Use creator order (0,1,2,4,8,3,5,6). Partition even masks x into ten bins g=5(x mod 2)+popcount(x AND 30). The sizes are (4,16,24,16,4,4,16,24,16,4). For each nonempty subset I let P be the sum of its diagonal projectors on X. Each projector belongs to the corrected GL4 commutant by the exact decompositions in [the audit](AUDIT.md).

Take the full charge span of (P ⊗ 1)v, restoring the active factor. This does **not** mean projecting every field on the radical factor. Matrix units give exactly the multiplicity subspace corresponding to im(P transpose) in X*. Equivalently its odd part consists of (A ⊗ 1)v with A=AP. The input column index matters. Since P commutes with corrected GL4 and v is invariant, the span is stable under the declared joint action. Complementary P give complementary generic spans. Each bin contributes its size times 65536 generic dimensions.

For descent use the archived count conjugation with t²=δ: T_t multiplies count j by t^j, and Q_i(δ)=t T_t Q_i(1) T_t^{-1} for radical charges. In particular the number projectors Q_i(δ)Q_{15-i}(δ)/(2δ h_i) are transported from the reference ones. Their commuting products and complements select individual masks. They are defined over K, and act on the marked t^-5 T_t v. No claim of regularity of these projectors is needed. Take the resulting generic equation space S_{I,K}, then intersect with S' to get S_I, and intersect D_K^{-1}S_{I,K} with E' to get E_I. These are saturated, graded and stable. This constructs actual proper subpairs for every nonempty proper I, independently of the screen.

## Which subpairs cannot carry the wave?

The map coker D_I → W is injective: an integral preimage in E' must belong to E_I by generic invertibility. If there were a nonzero image, take a nonzero ordinary read in the active Morita corner. After flat extension to the t-trait write its integral equation representative as T_t sum_n t^n z_n with coefficients in the reference span for I. Only count five contributes to ρ, hence the read comes from pr_5 z_{-5}. Integrality requires pr_3 z_{-5}=0 (also pr_1=0). Take odd count parity and average for corrected GL4: both preserve the subspace and these constraints, and the ordinary corner is scalar. Thus a nonzero read needs a nonzero invariant A=AP with zero count-three projection. This is a necessary test, not a test of the separate ordered product.

Each of the 22 archived commutant basis maps has input in a single bin, so the subset with input in I is a basis of that invariant problem. We restrict to the 21 saved count-three rows of these maps on v. No count-five wedge row is used. A nonzero full-column minor at a good prime proves rational injectivity, hence zero cokernel for that subpair. No pinned zero is promoted to a global zero.

Both primes certify the same 538 nonempty masks out of 1023, including all ten single bins. Among these are 36 complementary pairs. The largest excluded size found is 84. Failure of this screen for the other masks is not evidence of a wave. The full mask carries it by the parent certificate. These masks do not exhaust arbitrary multiplicity subspaces.

## An explicit complementary pair and the exact consequence

Masks 121 and 902 select 44 and 84 generic copies, respectively. These are **not** the particle polarizations. Both restrictions of D are isomorphisms over R. Put ΔE=E'/(E_121 + E_902) and ΔS=S'/(S_121 + S_902). Both are finite length since the generic sums are direct and exhaustive. As D is injective and takes the first sum onto the second, there is an exact sequence

    0 → ΔE → ΔS → W → 0.

Thus length(ΔS) - length(ΔE) = 256. This argument applies to every certified complementary pair. Equivalently the two separate special kernels vanish even though the parent special kernel is the full 256. This is a result about the matched lattices and their reduction, not extra states or strict off-shell closure. Full transverse Spin(9) simplicity of V is unaffected. The ordinary origin 583 and matched-image defect 329273 are separate invariants.
