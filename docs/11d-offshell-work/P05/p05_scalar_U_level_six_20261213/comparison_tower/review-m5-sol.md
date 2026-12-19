# Supplemental hand audit: rank one and the compact dimension bound

For STRICT-DECISION.md, outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

Sol turn 01a275d7-4f76-72f0-8bac-00f713f1df80 at 2026-12-14T18:36:37.920242+00:00. This extends M5-REVIEW without changing the reviewed files. Hand check only.

- M5-UNIFORM.md 1caa0ed554910582ee4c9f970ade202315786aaa5884baa84139eef848359bdf
- M5-VERTEX.md 75a496154c5cbeec6985e19696b0441a1ae5621adab4904578e36c33609d2d3d
- ten_m5uniform.rs ba163a0cfed0b712040b8b5a14b44f3d9b574b719572b54ef19af6f5ba456ddf
- m5-window.sha256 d656d610f08231261189de3fd18ede45e3709fd64d4695171903e0743e597302

**A. Rank-one exclusion stands for all 105 flats.** `ten_m5uniform.rs` checks the required quantifier: for each of 102 rows, it chooses one prime power whose prime avoids every listed support-basis index. That choice survives simultaneous diagonalization of any off-circle element with the target profile. For rows 156, 170, and 171, the separate mod-three check rules out every alternative sign profile by the rank-three ceiling. No assumption on the order of the full component group is needed.

**B. The residue argument stands.** The Clifford bivector has the stated commutator and leaves a semisimple commuting circle operator. Components can exchange the two Clifford blocks or reverse the circle weight, so simplicity gives a single orbit of size 1, 2, or 4 with equal multiplicity. Dividing out that common multiplicity before reduction leaves a nonzero power of two modulo the odd prime. This does not require full Clifford rank or vertex finiteness.

**C. `M5-VERTEX.md` B4 also passes.** For \(j<4\), the compact stabilizer bounds are \(16,11,10,13\). For \(j=4\), dimension at least 17 forces a projection of dimension at least 11 into \(\mathfrak{so}(6)\). If proper, that projection would act faithfully on its orthogonal complement of dimension at most four, which is impossible. The full projection and the nonzero kernel of projection to \(\mathfrak{so}(4)\) then force a pure \(\mathfrak{so}(6)\) factor. It fixes no nonzero transverse five-form on \(4+6\). This separately obstructs a finite vertex presentation with nonzero simple \(A\) and nonzero \(B\), not arbitrary nonfinite lattices.
