# Four vectors and two two-forms attain the untilted bosonic wave bound

The [faithful-readout lower bound](six-four-partner-little-group-20261202.md) is sharp at the level of linear equations on the bosons of the two untilted gravitino copies. Use the six independent potentials of the [split ordinary gauge chain](p05_doublet_partner_gauge_chain-20261202.md): A+, H+, B+, A−, H−, B−, where B denotes a two-form and both copy labels are in signed weight +1.

For each A use its ordinary Maxwell equation d⋆dA=0. For the other fields impose the two independently measured relations:

    dB+ + i ⋆dH+ = 0,       dB− − i ⋆dH− = 0.

These are curvature equations. Each one-form still has its own gradient gauge, and each two-form has its own exterior-gradient gauge including scalar reducibility. No new gauge, inverse momentum, multiplier or action is assumed. The system is the direct sum of the [one-copy curvature equation](six-mixed-duality-equations-20261202.md) and its opposite-phase counterpart, with the relative signs fixed by the [literal partner extraction](p05_doublet_four_partner_locality-20261202.md).

There are 40 field coordinates and 12 independent gauge directions at nonzero momentum. At pure timelike and spacelike representatives the equations have rank 28: only gauge remains. At e0+e1 and 5(e0+e2) the rank is 16: exactly 12 complex bosonic wave modes remain modulo gauge. The fixed four triplets span this entire quotient, with vector-curl rank 12 and tensor-curl rank 6. Flipping the two measured phases while keeping the measured waves fixed gives a rank-six residual. Lorentz covariance and homogeneity of the individual equations carry the counts to the corresponding nonzero orbits. No zero-momentum count is included.

This constructs the correct **bosonic solution space**, not an auxiliary action, fermionic transformation, or off-shell multiplet. Using these equations inside a supersymmetry bracket would test only on-shell closure. [Exact check](six-partner-spectrum-20261202.json) and [checker](../../../scripts/offshell11/p05_six_partner_spectrum.py).
