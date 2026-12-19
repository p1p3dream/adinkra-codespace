# The new 36 parameter and field pass the null readout test

**Result.** The selected new parameter and field add no further missing type under one null rotation in the cohomology readout. For the literal parameter \(v\), the count-two 9 returns to the existing vector parameter with coefficient **\(-64\)** in the injection below; the 84 and 231 are exact. The corrected field rotation of \(\tau\) vanishes in cohomology. This is not a regular chain-level Lorentz lift.

## Parameter

Reconstruct \(v=T(0)\) from the saved [length-one certificate](p05_full32_cartan_missing_36_first_bockstein-20261203.md) and bind the evaluation hash. Apply the actual corrected rotation to this cochain, including its compact action on the antisymmetric spectator. Use the trace-dual Casimir to split \(V\otimes\Lambda^2V=9+84+231\). The projectors have ranks 9, 84 and 231, sum to the identity and commute with the compact simple generators.

The allowed 9 is the actual archived \(z\) embedded as
\[
 (\iota z)_{a;bc}=g_{ab}z_c-g_{ac}z_b ,
\]
with \(g\) the inverse of the raw-trace metric in the pinned spectator conventions. Only this channel is allowed an old parameter. Genuine degree-one Cartan sources were reconstructed by the compact character and dense-orbit stabilizer equations.

| Channel | Boundary / allowed / appended rank modulo the good prime | Exact equality | Primitive support |
|---|---:|---|---:|
| 9 | 8 / 9 / 9 | \(N'v|_9=-64\iota z+d_0b\) | 1,564 |
| 84 | 13 / 13 / 13 | Boundary | 7,588 |
| 231 | 13 / 13 / 13 | Boundary | 15,485 |

The equalities are checked over the rationals on all evaluated coordinates. No commutativity assumption on \(N'\) acting on \(v\) was used.

## Field

The retained rotation is the lambda vector field plus a constant right-Clifford term proportional to \(D_kR_\mu\). The lambda parts commute with one another and with the cochain term. At null, the commutator of the right-Clifford terms is quadratic in radicals, from \([D_kR_\mu,D_lR_\nu]=-\{D_k,D_l\}R_\mu R_\nu\). The coefficient arrays are bound in the receipt. The sealed individual field identities imply \(R_\mu R_\nu[\omega_v]=0\) at null: the first radical charge gives the old spinor and the second is a boundary there.

Write \(\tau_{ab}=N'_a[\omega_{v,b}]-g_{ab}[\omega_s]/9\). The already checked 44 vanishes and this remainder is antisymmetric. Since \(N'_c[\omega_s]=0\), the tensor \(N'_c\tau_{ab}\) is symmetric in \(c,a\) from the commutator on \(\omega_v\), and antisymmetric in \(a,b\) from the definition. Applying these symmetries around the three labels negates the same tensor, so it is zero in characteristic zero.

## Physical active term

The restored term is \(+\frac12 T_{\mu i}h^{ik}S_kR_\mu\). The sealed single-charge maps give \(R_\mu v=-C_\mu p_s\) and \(R_\mu\tau=C_\mu\chi_s\) modulo genuine boundaries. The resulting active term is not zero: the coefficient arrays have 1,120 entries each, with opposite signs, and land in the allowed active descendants of the existing spinor parameter and field. This is a conditional check of the selected null-fibre readout, not full Lorentz transport of the pinned action or complex.

[Receipt](p05_full32_cartan_new_36_null_lorentz-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_new_36_null_lorentz.py).
