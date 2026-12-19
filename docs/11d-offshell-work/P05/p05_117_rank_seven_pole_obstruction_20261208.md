# Seventh independent pole condition for the standalone 117 regularity test

**Ward audit resolved:** The raw Laurent and chart stencils can differ, but they agree on the complete compact-covariant quartic family used here, with the verified projection order. The determinant and its kernel bound apply to this regularity test. [Equivalence proof](p05_117_ward_equivalence_20261208.md) and [dependency receipt](p05_117_ward_equivalence_20261208.json).

The two degree-one columns and the five degree-three columns together have no nonzero pole-free combination. The first six pole constraints have a unit six-row minor, 61490 modulo 65521. With the seventh coefficient (C35) set to one, the combination passing those six constraints is (26547,30605,24235,3213,36132,60313,1), ordered as old 210, old 120, Hodge 210, contraction 120, contraction 210, Hodge 120, C35. Its seventh pole at (1,1,254,65215) reads 20524. Clearing the last column against the first six preserves the determinant, giving 61490 times 20524, or 20779 modulo 65521. The separate witness value -512 is not used in this calculation.

This nonzero minor gives a characteristic-zero rank lower bound of seven in the 15-column test. Any nonzero pole-free combination must involve at least one degree-five or degree-seven direction. Its lower-degree coefficients need not vanish when higher-degree columns are present. The common kernel has dimension at most eight, not exactly eight. No ordinary-wave or global irreducibility conclusion follows.

The companion JSON includes the six-row substitution, selected seventh read, and signed block ledger. The block sums were recombined without a new physical contraction.
