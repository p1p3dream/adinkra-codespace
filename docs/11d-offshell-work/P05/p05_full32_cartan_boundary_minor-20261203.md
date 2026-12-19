# The Cartan quotient kills the ordinary null wave

**Result.** At the pinned nonzero null momentum and radical count three, the incoming differential on the Spin(9)-invariant active-Clifford multiplicity sector of the Cartan quotient has rank six. The ordinary \(44+84\mid128\) source multiplet therefore maps to zero in Cartan \(H^3\). This is exactness on the whole Cartan cone, not on a radical-only slice. It does not establish a direct sum, a descended kinetic or measure, or vanishing in unrelated Cartan sectors.

The [compact count](p05_full32_cartan_compact_panel-20261203.md) gives dimensions \(10\to6\to0\) at ghosts \(2,3,4\). Use the induced Spin(9) action on \(\operatorname{Hom}_{\mathrm{Cl}}(S,-)\), not a stabilizer of a chosen Witt vacuum. The source wave simple has trivial compact multiplicity and belongs to this preserved radical count. A nonzero minor needs only genuine global source cochains and coefficient functionals, not an evaluation set separating all cochains in other sectors.

## Transport of global polynomial cochains

Use the sixteen degree-two global gravitational invariant cochains from the [archived polynomial gauge calculation](../../scalar-superfield-pure-spinor-raw-n8-actual-image-20261201.json), with bidegree dimensions \(6,8,2\). Only their saved values are used, not a fit of cochains to a point. At \(\lambda_*=e_0+e_7+e_{24}+e_{31}\), labels 0 through 15 are radical and 16 through 31 active. The coordinates \((r,u,m)\) are the radical lambda degree, active multiplicity index, and dual radical exterior word.

The compact torus weight functional \((-1,-1,-1,-1)\) on doubled weights gives exponents \((-4,2,-2,4)\) on the four inputs. Independently rescale the radical and active inputs by \(t^4\) and \(t^2\) respectively, obtaining
\[
 \lambda(t)=e_0+t^6e_7+e_{24}+t^6e_{31}.
\]
The gravitational ideal respects both input degrees by total degree and boost, so the path stays on the gravitational cone. Evaluation of an equivariant polynomial cochain of bidegree \((2-r,r)\) therefore equals \(t^{2(2-r)+4r}\) times the compact torus action on its saved value. On coordinate \((u,m)\) the weight of that action is \(w(m)-w_{\rm dual}(u)\). Keeping net exponent zero gives the actual specialization to \(\lambda_0=e_0+e_{24}\). Restricting the original polynomial cochain coefficientwise gives a global Cartan cochain; the computation evaluates that cochain at \(\lambda_0\). It does not assert that arbitrary stabilizer values extend.

The limit is on the actual Cartan orbit. In doubled \(B_5\) coordinates the weight difference is \((-2,-2,0,0,0)\). The literal Clifford two-form word \((6,7)\) for that long root squares to zero and sends \(e_0\) to \(4e_{24}\). The exponential of a quarter of that operator carries \(e_0\) to \(\lambda_0\). The vector and two-form quadratics also vanish there.

## Characteristic-zero minor

The degree-two differential uses the signed active Clifford action and the radical exterior wedge in the same dual convention. The replay reproduces all 47 archived incoming rows at \(\lambda_*\) and checks the differential squared on all sixteen specialized columns at \(\lambda_0\).

Six selected output coefficients of radical degrees \(0,0,1,1,1,2\) on zero-based input columns \(2,3,4,5,8,12\) give
\[
\begin{pmatrix}
-8&-8&-32&56&0&0\\
0&0&48&-48&0&0\\
8&24&24&0&-8&4\\
0&4&0&0&-2&1\\
-4&0&0&0&0&3\\
0&0&0&0&4&0
\end{pmatrix},
\qquad \det=589824 .
\]
The lower bound equals the entire compact target dimension. The restricted wave is a boundary, so the Cartan ideal complex contains a lift of the ordinary class. Uniqueness in this sector follows from the separate [degree-one check](p05_full32_cartan_ghost_one_minor-20261203.md), not from this minor alone.

Replay from the repository root using the [checker](../../../scripts/offshell11/p05_full32_cartan_boundary_minor.py). The [exact receipt](p05_full32_cartan_boundary_minor-20261203.json) identifies the coefficients and source columns. No physical cocycle expansion was used.
