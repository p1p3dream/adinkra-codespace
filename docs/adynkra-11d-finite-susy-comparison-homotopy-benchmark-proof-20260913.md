# Nonzero-transfer finite supersymmetry homotopy benchmark

The explicit 16-dimensional exterior coefficient complex in the accompanying
analytic note is evaluated over F_65521, retaining both lambda variables,
both formal momentum variables, both theta variables and all input columns.
No favorable momentum evaluation replaces polynomial coefficient checking.

All 7676928 scheduled coefficient comparisons pass: finite-series tails,
chain map, nilpotent delta, transferred charges, signed comparison homotopies
and the two-generator target supercharge algebra. There are 32 nonzero
homotopy coefficients and 16 nonzero transferred-charge coefficients.
Changing the transferred charge sign produces 48 residuals; changing the
homotopy sign produces 112 residuals. Both controls must fail.

All four validation modes pass and agree byte-for-byte. Payload SHA256:
6a3e4d91c75997112cb0841279d2a03e1f0120241167e5d761d3845c98701b9f.
Normal execution took 0.185647s and replay 0.196710s. Coefficient generation,
Euler-denominator division and all operator comparisons are GPU operations.
Host work is compilation, orchestration, file I/O and artifact hashing.

This checks the signs of the finite generator-level comparison circuit in
a small example with nonzero transferred charges and nonzero homotopies.
The 11D formula still rests on the analytic contraction argument and its
bound D-squared identity. No full 11D homotopy expansion, all-arity coherence,
printed-source phase join or irreducibility theorem is claimed here.
