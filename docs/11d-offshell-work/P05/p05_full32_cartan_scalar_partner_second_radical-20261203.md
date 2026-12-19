# Scalar-generated spinor has length one; both second radical projections are exact at null

The [scalar attachment](p05_full32_cartan_scalar_attachment_partner-20261203.md) requires a new count-four spinor at null. On the pinned trait this spinor has torsion length exactly one. At the null point, neither the 36 nor the 84 projection of the literal antisymmetric second radical variation requires another cohomology class. The latter statement does not establish exactness away from null.

## The count-four spinor on the full trait

Write \(d=d_0+\delta D\), \(R=R_0+\delta R_1\) and take the actual archived \(t_s=\sigma+\delta u_s\), \(\omega_s=Du_s\), with \(dt_s=\delta^2\omega_s\). Use the signed wedge with the spinor metric for \(R_0\), and contraction for \(R_1\), in the same normal convention as \(D\).

The ghost-one count-zero spinor space at the evaluation point has 40 weight coordinates, 248 stabilizer equations, and one genuine cochain. In its normalized basis the literal equation \(d_0a=R_0\sigma\) has coefficient \(-42263396860506931200\). The checker verifies this equality and constructs
\[
 p_0=Da-R_0u_s-R_1\sigma,\qquad p_1=-R_1u_s .
\]
These have 820 and 3,932 evaluated entries. The three exact coefficient checks are \(d_0p_0=0\), \(Dp_0+d_0p_1=R_0\omega_s\), \(Dp_1=R_1\omega_s\). Thus \(d(p_0+\delta p_1)=\delta R\omega_s\). The already certified nonboundary of \(R_0\omega_s\) proves that \([R\omega_s]\ne0\); its annihilator is exactly \((\delta)\). No count-four rank replay is needed.

## The two second radical projections at null

The metric-dual antisymmetric pair is the signed double wedge acting on the actual \(\omega_s\), with the ordered-pair wedge convention. The spectator is \(\Lambda^2\mathbf{16}=\mathbf{36}\oplus\mathbf{84}\). The trace-dual compact Casimir on this spectator gives eigenvalues \(7/2\) and \(9/2\) in these conventions. Its projectors are checked for idempotence, rank, and commutation with the compact action.

For each projection in ghost three and count three, the checker verifies closure and constructs a rational primitive from genuine ghost-two cochains. The stabilizer kernels at the dense evaluation orbit are checked over the rationals, and their dimensions agree with the compact character by radical lambda degree. A modular minor only selects the columns and rows for the solve. Exact substitution into every evaluated coordinate proves the two boundary statements.

| Projection | Source multiplicities by radical lambda degree | Literal support | Primitive support | Identity |
|---|---|---:|---:|---|
| 36 | 24, 25, 5 | 528 | 7,800 | \(d_0b_{36}=P_{36}R_0^{\wedge2}\omega_s\) |
| 84 | 34, 35, 7 | 981 | 16,790 | \(d_0b_{84}=P_{84}R_0^{\wedge2}\omega_s\) |

This does not lift either second primitive through the trait and does not establish closure of the enlarged scalar and spinor attachment.

The [receipt](p05_full32_cartan_scalar_partner_second_radical-20261203.json) gives the explicit coefficients, support sizes, and canonical evaluation hashes. Replay the [checker](../../../scripts/offshell11/p05_full32_cartan_scalar_partner_second_radical.py) with `--part length`, `--part 36`, or `--part 84`.
