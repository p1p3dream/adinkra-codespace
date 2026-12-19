# Homogeneous grade-28 regular four-form source exclusion

The complete grade-28 polynomial four-form source Hom has two channels: q0 theta28 `00010` and q1 theta30 `00100`. The q0 map is nonzero on the regular transverse `ker i_p` and therefore cannot descend through the old curvature relations. The sole regular-descending channel is q1 `Z3(i_p A)`.

At `p=z`, `A=z∧v1∧v2∧v3`, the exact three-form duality gives `B3Z3=16`. Its typed q1 payload has two records, `P06PSGH1` formal degree two; the reverse-mask and Clifford metric phase roundtrip exactly through the CUDA adapter. It is not a theta-degree-30 bit mask passed directly to the kernel.

The optimized CUDA stream checked all 1,639,960 weight-block cells. Normal, replay, memcheck, and synccheck gave byte-identical sparse binaries and reports, with zero sanitizer errors. The raw `Fhat` image has 548 nonzero cells. The source constraints do not vanish: `M_+` and `M_-` each have four nonzero cells, with cell 740788 equal to `−31,680` and `+31,680` respectively; `N_old` has 60,608 nonzero cells, with cell 13884 equal to `−16,640`. Changing one of the two source coefficients by one changes the sparse binary and those residuals.

The q1 channel is one-dimensional and its longitudinal Spin(10) `120` highest input has a nonzero residual. Equivariance and polynomial density therefore exclude every nonzero homogeneous grade-28 **strict source-level regular-G4 map** into either `C_+` or `C_-`. This says nothing about image-only descent modulo `ker Fhat`, mixed grades, or another parent or compensator.

The exact GPU seal is `actual-image-curvature-fourform-grade28-regular-g4-source-no-go.json`, SHA `88048b4fd59ad26c8d21d2b5c54980a77264590d1c29a4652c32ac73febe98e7`. The independent typed-source and full-row replay is `actual-image-curvature-fourform-grade28-q1-source-membership-independent-audit.json`, SHA `1d3eee13473a4f4102021d9015fe97b3ea5516abc682705c655530a45aa0bac4`. The finite Koszul inventory independently confirms one regular descendant at grade 28.
