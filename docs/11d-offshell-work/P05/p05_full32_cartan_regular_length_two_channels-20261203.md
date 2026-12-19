# The remaining three length-two Lorentz projections pass

**Result.** Vector to raw scalar trace, vector to 44, and scalar to vector all pass as projected even chain maps on the transported pinned trait. The scalar-to-vector coefficient is **\(1152\delta\)** on both the parameter and field. This coefficient was fitted from the order-one residual, not taken from the vector/36 test.

Use the [verified regular corrected operator](p05_full32_cartan_regular_lorentz_operator_gate-20261203.md) with \(t_{\rm phys}=-2\delta_{\rm red}\), and the actual two length-two pairs \((t_v,\omega_v)\) and \((t_s,\omega_s)\). For each projection write \(Z,Y\) for the parameter and field differences from the specified relative readout. The raw-trace target is \((t_s,\omega_s)\), with coefficient one in the raw convention. The 44 has no relative target. For scalar to vector, fit \(\kappa\) in the common target \((\kappa\delta t_v,\kappa\delta\omega_v)\).

The solve uses genuine compact ghost-one basis cochains. It finds a leading primitive for \(Z_0\), includes every degree-zero primitive freedom in the first-normal solve, then obtains regular \(q=(Z-db)/\delta^2\). For scalar to vector the leading primitive has no freedom, and the allowed \(z\) column is nonboundary in the first-normal quotient. The coefficient \(\kappa=1152\) is therefore unique in this chart. Both normal coefficients of the actual \(t_v=z+\delta u\) are used in subtracting \(\kappa\delta t_v\).

| Projection | Leading primitive freedom | Supports of \(b_0,b_1\) | Support of \(q\) |
|---|---:|---:|---:|
| Vector to raw scalar trace | 0 | 0; 884 | 3,029 |
| Vector to 44 | 1, retained | 733; 22,676 | 93,598 |
| Scalar to vector | 0 | 24; 1,668 | 8,884 |

The checker verifies \(dZ=\delta^2Y\), \(Z-db=\delta^2q\), and \(dq=Y\) against the literal cochains coefficient by coefficient. Nothing was assumed about the field differences vanishing literally at null. The saved length-two vector/36 projections, charge brackets, other length-one channels, and the Lorentz Lie brackets were not rerun or inferred from these identities.

[Receipt](p05_full32_cartan_regular_length_two_channels-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_regular_length_two_channels.py).
