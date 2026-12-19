# Ordinary bosonic kinetic on the tilt-stabilizer weight +2

This is the **ordinary target**, independent of the candidate harmonic action. Let p have components along 0,1,2,3,4,7, let eta=diag(-1,1,1,1,1,1), and put s=pᵀ eta p. Use the six components C_(a omega) followed by H, w⊗w, sigma and b8 from the [first-order comparison](six-auxiliary-panel-20261202.md). The opposite weight is the conjugate test field. In the archived variational normalization the complete ten-column bosonic symbol is

    diag(8 [s eta - (eta p)(eta p)ᵀ], s diag(4,4,8,8)).

The [checker](../../../scripts/offshell11/p05_six_ordinary_root_kinetic.py) independently reads the ordinary Euler payload, restores the same three-form action weight as the first-order test and compares every one of the 21 quadratic momentum coefficients. It also verifies that the image of all ten columns in the full 231 equation coordinates is recovered from this pairing, with the dual off-diagonal metric multiplicities. It does not infer the symbol from the rank at a single wave.

For nonzero p off the cone the only kernel is the Maxwell gauge (p,0). At nonzero null p the symbol has rank one, giving nine null vectors before gauge and eight physical ones after gauge. In temporal gauge the vector determinant is -8^5 p0² s⁴: the p0 factor is excluded by the gauge chart, not a new physical pole. Including the four scalars gives a nonzero constant times p0² s⁸. On the physical null space the normal form with respect to s has weights (8,8,8,8;4,4,8,8) in a spatial orthonormal transverse vector basis and the specified scalar coordinates, up to the common Fourier/action convention. These are the weights the candidate must reproduce; this check is not a result about its kinetic or the fermion residues.

[Machine receipt](ordinary-root-kinetic-20261202.json). Replay: python3 scripts/offshell11/p05_six_ordinary_root_kinetic.py.
