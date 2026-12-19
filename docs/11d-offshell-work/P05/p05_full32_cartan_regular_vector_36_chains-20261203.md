# Both vector/36 maps pass on the transported regular trait

**Result.** The two specified even chain-map projections pass with the differential-forced normal factors. This uses the regular corrected stabilizer after the explicit base change \(t_{\rm phys}=-2\delta_{\rm red}\), not the constant null operator. The result does not test the other Lorentz channels.

Write \(t_v=z+\delta u\), \(\omega_v=Du\), so \(dt_v=\delta^2\omega_v\). For the 36 use the actual \(T=v+\delta b\) and \(\Omega=\tau+\delta Db\), with \(dT=\delta\Omega\). Their evaluation hashes bind the literal representatives. The [operator receipt](p05_full32_cartan_regular_lorentz_operator_gate-20261203.md) verifies the geometry and the commutators in the common normal coordinate. The computation uses both polynomial coefficients of \(N'(\delta)\), including the opposite lambda tangent, the spectator action and the right-Clifford contraction.

## Vector to 36

Use \(\delta T\) as the relative parameter target and \(\Omega\) as the field target:
\[
 Z=P_{36}N't_v-\delta T,\qquad
 Y=P_{36}N'\omega_v-\Omega.
\]
The literal \(Y(0)\) vanishes. Reconstruct the previously certified null primitive \(b_0\), then solve \(d_0b_1=Z_1-Db_0\) with the genuine count-three incoming basis. The resulting two coefficients have 808 and 22,192 entries. With \(b'=b_0+\delta b_1\), the checker constructs the regular \(q=(Z-db')/\delta^2\), with 74,535 entries. It directly verifies \(dZ=\delta^2Y\), \(Z-db'=\delta^2q\), and \(dq=Y\) coefficient by coefficient.

## 36 to vector

Use the literal injection \(\iota\) and coefficient \(-64\) from the null readout. The relative parameter target is \(-64\iota t_v\); the field target is \(-64\delta\iota\omega_v\). The checker verifies \(dZ=\delta Y\) for these differences. The saved null primitive has 1,564 entries; dividing once gives regular \(q\) with coefficient supports 9,224 and 48,346. Both \(Z-db'=\delta q\) and \(dq=Y\) hold on every coefficient.

These are two projected chain identities along the transported pinned trait. They do not imply a full Lorentz action, a covariant kinetic, or a new charge-bracket result.

[Exact receipt](p05_full32_cartan_regular_vector_36_chains-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_regular_vector_36_chains.py).
