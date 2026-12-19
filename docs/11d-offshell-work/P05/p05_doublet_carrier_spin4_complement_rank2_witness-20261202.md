# P05: One exact rank-two \(H_{33}\) passes both \(c=0\) tensor detectors

**Both \(14\times14\) tensor detectors have exact rank nine** for the same rank-two Hermitian \(H_{33}\). The pulled-back high block has inertia \((1,1,18)\). Each detector has inertia \((7,2,5)\). The witness is specified as an isolated real algebraic root of rational quadratic equations, certified by an exact contraction on a rational box. It is not a floating-point rank claim, a whole tensor-block witness, or a complement realization.

## Bounded shared ansatz

Use the literal factorization and the involution \(\tau\) exchanging visible copy slots \(A,D\). Restrict to the even sector \(A=D\). A diagonal unitary rephasing on the detector and flavor coordinates puts all three congruence maps and the baseline inverse in a real form. The checker verifies both this reality and \(\tau T=T\) for the displayed embedding \(T:\mathbb R^{12}\to\mathbb C^{20}\). The two detectors then give the same core equation up to the previously certified swap and permutation of Kraus slots.

Write \(U\) for a real \(12\times2\) factor and set \(J=\operatorname{diag}(1,-1)\). The actual high block is
\[
 H_{33}=T U J U^{\mathsf T}T^\dagger .
\]
With the pinned weights \(4,2,4\), the reduced core is
\[
 C=\operatorname{diag}(J/4,J/2,J/4)
   -V^{\mathsf T}S_{0,\mathrm{real}}^{-1}V .
\]
The matrix \(V\) consists of the three real, phase-adjusted images of \(U\). Impose \(C=vv^{\mathsf T}\) with \(v\in\mathbb R^6\). Its upper triangle is 21 rational quadratic equations in the 24 entries of \(U\) and six entries of \(v\).

## Exact existence certificate

The archived rational seed fixes nine coordinates and bounds each of the remaining 21 coordinates within radius \(10^{-8}\) of a rational center. It also gives a rational approximate inverse \(A\) to the derivatives in those coordinates. A bounded local numerical solve supplied only the seed. The verifier does not call a numerical solver or use numerical rank.

Let \(F\) be the vector of the 21 exact coefficients, \(x_0\) the center, and \(B\) the closed max-norm box. The checker proves with rational arithmetic
\[
 \sup_{x\in B}\|I-A\,DF(x)\|_\infty<0.000547,\qquad
 \|A F(x_0)\|_\infty<9.90\cdot10^{-12}.
\]
The first bound is the rational center defect plus the exact quadratic Hessian row-sum bound over the box. It also implies that \(A\) is nonsingular. The two bounds prove that \(x\mapsto x-AF(x)\) maps the box strictly into itself and is a contraction. Thus \(F\) has a unique exact root in the box. The root has a nonzero \(2\times2\) minor of \(U\) (absolute lower bound \(1.34804\)) and a nonzero last component of \(v\) (absolute lower bound \(3.15352\)). No rounding of the root is used for the rank conclusions.

The root gives core inertia \((1,0,5)\) and hence detector inertia \((9+1-3,5-3,5)=(7,2,5)\) by exact Schur congruence. The \(\tau\)-even relation propagates it to **both** detectors. One compatible \(c=0\) positive multiplicity allocation is \((5,7,8,4,7,1,4)\) in the pinned isotype order. Allocation compatibility and the two detector ranks do not certify the rest of either tensor block, the other isotypes, or a full complement return.

[Exact verifier](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank2_witness.py) · [Rational box and preconditioner](p05_doublet_carrier_spin4_complement_rank2_witness_seed-20261202.json) · [Exact receipt](p05_doublet_carrier_spin4_complement_rank2_witness-20261202.json).
