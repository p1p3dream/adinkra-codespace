# Unit-input quartic dual receipt

In the archived raw vector labels take p=-e0 (p squared = 1) and
a=(e1+e6) wedge (e2+e7) wedge (e3+e8). The three factors are transverse
and orthonormal. The 330 input is p-flat wedge a. The highest component
of Y is normalized by the first surviving coefficient modulo the genuine
incoming highest-coefficient frame: mask 364544,
coefficient 1. The literal coefficient and remainder are saved below. The
signed Witt-to-raw frame and archived Artinian graph transport all coefficients,
including the exterior signs. The coefficient of the highest standard slot
in the raw t(x1) convention is -1 and is included in U.

In the graph coordinates, lambda=Mx and theta=Mxi, with M the stacked
archived T and the active identity. The multiplier t is left exterior
multiplication by x^T(M^T C Gamma(p) M)xi. The rational normal-form
bases and multiplication table come from the vector and two-form
quadrics restricted to this graph. No modular reconstruction is used.

Q0Y=0 and Q0U=tY were checked in the full reduced normal forms with exact
rational coefficients, not only the highest-weight coefficient. The
common right-hand side has 61,152 nonzero coordinates. Y has 16,000 and
U has 69,772. The literal left product tU has 160,160. It is closed because
Q0t=0 in the quotient and t^2=0. Its nonzero cochain support does not
decide its class or the subsequent physical pairing.

The coefficient records store [zero-based basis index, increasing exterior
mask, integer numerator], with a shared positive denominator. The basis
lists b2 and b3 in graph-exact-low.json apply to Y/U and tY/tU respectively.
There is no change to the cubic condition on w2 or the physical normalization
eta=-1/2. The common-cubic determinant expression remains the next pairing
condition; this receipt contains no evaluation of it.

| File | SHA-256 |
| --- | --- |
| `abstract-coefficients.json` | `c1850e09cdf2d1cf556d0b0839bddc0f693c96d3a8ab3ff8b168d5a2973ac2f0` |
| `signed-weight-to-graph.json` | `aa567e4b3937e89409363f33b03da5441a60f5c253185e92702560229c5accc8` |
| `unit-t-reduced.json` | `fe404b9dcce5ae8941512e71b7ca0484a390d97de523880e815fb36c2c62f8a9` |
| `graph-exact-low.json` | `a20faa40d87a1ef4c5eecdf9d1447db5242ee8d58161a53b62cf8f23fa07f7ce` |
| `Y.json` | `e047b164190ea5095eefd6ba74d312502842fc8c7e66a1ba78ed9dc14d6c7536` |
| `U.json` | `605fcc9db8f29ddabde643cf33962847fe356b041275b8d84afc397a45e4d965` |
| `tY.json` | `fd82baa5319b718f29e0aee9027273912619b072e114d3fed5f5c40547a7a81f` |
| `tU.json` | `61afdaa1fcbb38351847de2db8227a2df7935b7f6ae7aa0ce8d17137a87f321e` |
| `reduce_verify.py` | `51e89ec7c18702454625cdf456e2bd1c34b742919c748c9120e85394e566d2d9` |
