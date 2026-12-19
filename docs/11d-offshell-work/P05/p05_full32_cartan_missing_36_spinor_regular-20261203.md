# Regular single-charge identities for the length-one 36

**Result.** The selected length-one 36 passes both regular single-charge identities with the fixed return to the existing scalar-family spinor. The 16, 128, and 432 all pass. The 128 and 432 responses are boundaries, not independent field generators required by this return. No reciprocal charge map, enlarged bracket closure, or Lorentz-covariant extension is inferred.

Reconstruct the actual \(T=v+\delta b\) and \(\Omega=\tau+\delta Db\) from the [length-one certificate](p05_full32_cartan_missing_36_first_bockstein-20261203.md). Bind both coefficients by their stored hashes. Use the \(C_i\) determined by the [physical diagonal gamma calculation](p05_full32_cartan_missing_36_spinor_return-20261203.md) and the already fixed \(p_s,\chi_s\). In each compact projection set
\[
 Z=R_i(\delta)T+C_i p_s,\qquad
 Y=R_i(\delta)\Omega-C_i\chi_s .
\]
The saved genuine null primitive \(r\) satisfies \(d_0r=Z(0)\). This makes \(q=(dr-Z)/\delta\) regular. The new checker constructs both coefficients of \(q\) and directly verifies every normal coefficient of
\[
 dq=Y,\qquad dr-\delta q=Z.
\]
The field check constructs the literal response independently of the parameter identity; it does not merely infer equality from divisibility.

| Channel | Primitive \(r\) support | Supports of \(q_0,q_1\) | Supports of \(Y_0,Y_1,Y_2\) |
|---|---:|---:|---:|
| 16 | 2,716 | 16,376; 78,684 | 3,748; 24,993; 36,683 |
| 128 | 14,848 | 111,736; 521,089 | 30,378; 188,186; 254,890 |
| 432 | 28,744 | 307,854; 1,193,965 | 85,070; 466,776; 596,201 |

These identities concern this field and parameter pair on the pinned momentum line. They do not attach the 36 to the enlarged pullback or change the sealed bracket audit.

[Exact receipt](p05_full32_cartan_missing_36_spinor_regular-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_missing_36_spinor_regular.py).
