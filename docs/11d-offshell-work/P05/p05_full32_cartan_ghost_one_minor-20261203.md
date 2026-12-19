# The ordinary null wave lifts uniquely to the Cartan ideal in its compact sector

**Result.** In the Spin(9)-invariant active-Clifford multiplicity at radical count three and fixed nonzero null momentum, the Cartan differential \(d_1\) has rank four. Together with the [rank-six boundary at ghost three](p05_full32_cartan_boundary_minor-20261203.md), this gives \(H^2(B)=H^3(B)=0\) there. The ordinary wave lifts uniquely as a cohomology class **in this sector**, not as a representative or as an independently established full-supercharge submodule of the ideal.

## Five genuine degree-one inputs

Neither coefficient ring has linear relations. Every degree-one invariant cochain is an equivariant linear polynomial on its active or radical spinor input. In the archive's dual convention the exterior word has length \(13+r\) at ghost one, where \(r\in\{0,1\}\) is the radical lambda degree. The weight of coordinate \((u,m)\) is \(w(m)-w_{\rm dual}(u)\); the Lie action is the spin lift on \(u\) plus the exterior action on \(m\).

For compact weight \((1,1,1,1)\) in doubled coordinates the four simple raising matrices give:

| Radical lambda degree | Weight space dimension | Rank | Nullity |
|---|---:|---:|---:|
| 0 | 768 | 765 | 3 |
| 1 | 212 | 210 | 2 |

Lower each highest vector to all sixteen input weights. The checker verifies all four simple raising and four simple lowering identities for each weight of all five intertwiners, including zero input arrows. These 640 identities certify genuine global cochains.

## Rank and the ideal comparison

At the root-unipotent Cartan point \(e_0+e_{24}\), the replay checks \(d_2d_1=0\) on all five inputs. The four specified output coordinates on zero-based input columns \(0,1,2,3\) give
\[
\begin{pmatrix}
0&-4&-4&0\\
-8&4&4&0\\
-8&16&8&24\\
0&16&0&24
\end{pmatrix},
\qquad \det=-6144.
\]
The compact ghost-two space has dimension ten and \(d_2\) has rank six, so its kernel has dimension four. This makes the lower bound from the minor an equality.

For \(I=\ker(A\to B)\), apply the active matrix-algebra corner, fixed count and compact invariants to the short exact sequence of complexes \(0\to C(I)\to C(A)\to C(B)\to0\). These are exact operations. The neighboring terms of \(H^3(I)\to H^3(A)\) in the long exact sequence are \(H^2(B)\) and \(H^3(B)\), both zero in this multiplicity. This proves the isomorphism without expanding the ordinary representative. It does not prove vanishing in other sectors, a splitting of the field quotient, radical-charge closure on the lift, or a kinetic on the ideal.

Replay from the repository root using the [checker](../../../scripts/offshell11/p05_full32_cartan_ghost_one_minor.py). The [exact receipt](p05_full32_cartan_ghost_one_minor-20261203.json) lists the evaluated coefficients.
