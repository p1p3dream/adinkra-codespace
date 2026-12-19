# Regular second radical primitives for the scalar-generated spinor

Both antisymmetric projections, 36 and 84, have regular field and parameter primitives along the pinned momentum line. This holds for the **fixed** first spinor primitive, without a change by a closed term.

Use the polynomial \(p=p_0+\delta p_1\) from the [length-one certificate](p05_full32_cartan_scalar_partner_second_radical-20261203.md), with \(dp=\delta R\omega_s\). The checker reconstructs its two coefficients from the sealed cleanup and checks their hashes. In each projection, use identical metric-dual antisymmetrization in
\[
 Z=P R_{[i}p_{j]},\qquad Y=P R_{[i}R_{j]}\omega_s .
\]
The high and low charge terms come from contraction and signed wedge, respectively at first normal order and at null. The checker binds \(Y(0)\) to the archived literal cycle and verifies every coefficient of \(dZ=-\delta Y\).

For the **parameter** condition, solve \(d_0b=Z(0)\) using the genuine ghost-one, count-one compact cochains. A good-prime minor selects columns; the proposed rational solution is then substituted into every coordinate. For the **field** condition, set
\[
 q=(db-Z)/\delta=(Db-Z_1)-\delta Z_2.
\]
The just-verified parameter equation makes this quotient regular. The checker verifies every coefficient of both \(dq=Y\) and \(db-\delta q=Z\) on the same \(b,q\).

| Projection | Parameter source multiplicities | Support of \(Z(0)\) | Support of \(b\) | Support of \(q_0,q_1\) |
|---|---:|---:|---:|---:|
| 36 | 4, 1 | 260 | 808 | 6,512; 18,883 |
| 84 | 5, 1 | 547 | 1,580 | 11,330; 28,331 |

The two antisymmetric images are therefore exact on the full pinned trait, not only at null. This does not test the scalar symmetric return, higher coherence, or strict off-shell closure of the enlarged attachment. No Lorentz descent is inferred.

[Exact receipt](p05_full32_cartan_scalar_second_radical_trait-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_scalar_second_radical_trait.py), with `--type 36` or `--type 84`.
