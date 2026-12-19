# Complete fixed-sextuple theta-nine slice

The exact five-column witness fits the seven archived rows but fails on **52 of 364** rows of the full original sextuple slice. The first failure has active labels ((17,21,22)) and equals **(-845651i/10281600)** in source-minus-prediction convention. An explicit row functional annihilates all five columns and reads that same nonzero value on the source. This excludes the five-column span jointly with the earlier rows, not the full allowed (C_{10}) domain.

## Coverage

Fix (a=e_{16}+ie_{18}), (v=e_{20}), and radical sextuple ((0,1,2,4,5,6)). The packet contains each of the (inom{14}{3}=364) increasing active triples outside ({16,18}). None of these coefficient rows can see (M_kB_8), regardless of the (B_8) or lower-kernel choice.

The checker constructs 48 signed transformations from even transverse Clifford words and signed monomial double plane rotations. Each fixes both longitudinal gamma matrices, preserves (C), and preserves the radical sextuple as a set. Each sends (a) to (alpha a) with (alphain{pm1,pm i}), and sends (v) to (pm v). The six (q_0)-image/target polynomials all have lambda degree four, so (alpha^4=1); the remaining character is the spectator sign times the signed ordered exterior transport. The degree-one momentum blocks used in the actual (Phi_1) circuit intertwine literally: for each signed transformation the checker tests all 45,104 supported entries of (Q_{f,FB}(2k)) and all 208 supported entries of (Q_{g,FB}(2k)). The paired transpose and the zero complements follow by bijective signed support transport. The archived zero-momentum equivariance and the fixed transverse Euler input then apply to the full (-Theta(v)Phi_1) source, including both source branches.

The signed components give 74 orbits, of which 56 have a negative stabilizer and force all 308 covered rows to zero. Of the 18 remaining orbits, three representatives come from the prior receipt (covering four rows). The other fifteen were evaluated exactly using shared subset cofactors and the archived ((22222;0,0)) word tree. The new representatives cover the remaining 52 rows and **all 52 fail**. No weight path outside the archived tree was needed. The receipt lists every row and every orbit transport.

## First mismatch and reusable quotient row

Write (w_*=(0,1,2,4,5,6;17,21,22)). In order (C_{22},C_{013},L_{4eta},L_{4Pi_T},(22222;0,0)), the new literal row reads
[
 (0, -48i, -536i/75, 2656i/225, 4096/55).
]
The full source at this row is (-73i/1350), and the fixed witness predicts (10729i/380800).

Let (R_j) be the previous seven-row functionals in their original indexing, and (R_*) the new one. The exact quotient read is
[
 L=R_*-rac{7857i}{30464}R_0-R_5+rac{5115}{15232}R_2
      +rac{17i}{64}R_4+rac{1495}{4352}R_6 .
]
The five subtraction weights are obtained by solving against the certified previous pivots ((0,5,2,4,6)). Literal Gaussian substitution verifies (L(c_j)=0) for every one of the five columns and (L(s)=-845651i/10281600). Thus there is no alternative choice of coefficients within these five columns satisfying the old pivot rows and (w_*). Equivalently the joined block has column rank five and augmented rank six. The calculation does not exclude a new primitive direction. This quotient uses the cross-sextuple pivot rows as well as the first failing slice row; it is not a rank assertion for the slice in isolation.

The shared exterior pass used 8,096,822 sparse moves, below the 15 million budget, and the source/low-column cofactors used 47,919,722 sparse multiply-add contributions. Total runtime was 18.85 seconds, with 495,616,000 bytes peak RSS. No old theta-seven chart row or additional sextuple was evaluated.

[Receipt](p05_full32_metric_theta_nine_sextuple-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_theta_nine_sextuple.py). Use the [archived vector replay input](p05_full32_metric_c10_vector_exact-20261203-input.tgz) for the saved highest vectors and word tree.
