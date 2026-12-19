# First joint closure: polynomial obstruction confined to the active-zero locus

**Result.** Two exact reductions of the coupled \(Y_5,Y_7\) problem hold. Every compact-invariant, joint-cubic \(Y_5\) is in the weight-minus-two slot of a Lorentz vector copy. For \(Y_7\), multiplying the required closure source by **any active lambda coordinate** gives a polynomial zero-top joint-cubic primitive, with \(Y_5=0\). Also, the equation itself has a polynomial solution after restriction to the active-zero reduced cone. These facts do not give one global Spin(9)-invariant polynomial closed pair. The unresolved part is a polynomial lifting problem at the active-zero locus, not a failure at the earlier active-point probe.

## Exact low-degree module screen

Use the [pinned-top extension and closure convention](p05_full32_nonminimal_metric_joint_cubic_top-20261203.md). Put \(F=\lambda_{\rm sp}y_6\), where \(y_6=(d_kx)_{\theta^6}\), and \(q_0=\lambda\partial_\theta\). The coupled equations under consideration are
\[
 Y_7=-\Theta y_6+Z_7,\quad {\rm top}(Z_7)=0,\qquad
 q_0Y_5=0,\qquad q_0 Z_7+M_kY_5=F .
\]
All the displayed unknowns must obey the compact and joint-cubic constraints, in addition to any applicable source rows. No \(Y_5\) with a nonzero source condition is set to zero by fiat.

The literal normalizer Cartan has doubled boost weights \(+1\) on radical spin labels and \(-1\) on active spin labels. The tensor \(Y_n\) in this problem has homogeneous boost weight \(n-7\), including the dual spectator. Thus \(Y_5\) has weight \(-2\). Before fixing the weight, each fixed lambda/theta cochain space with spectator is a finite algebraic Spin(11) representation, using the ordinary pure-spinor coefficient ring. At theta degree five the total number of spinor slots is even, so the ambient irreducibles have integral, not half-integral, highest weights.

The following parabolic filter does not constrain an individual \(N_e\) alone. Let \(\mathfrak n\) be the nine-dimensional abelian raising space of weight \(+2\). In an irreducible Spin(11) module its common \(\mathfrak n\)-kernel lies in the top boost grade. To see this, each Levi highest vector in that kernel is also a highest vector for the whole algebra: the other positive roots are in \(\mathfrak n\). This pins its grade to the grade of the unique highest weight. For a joint-cubic tensor \(Y_5\) of grade \(-2\), all products of two raisers applied to it are in this kernel at grade \(+2\). If the irreducible's top is greater than \(+2\) these products vanish; descending the same argument forces its \(Y_5\) projection to vanish. Hence the largest first highest-weight coordinate is one, allowing only exterior powers of the defining vector among tensor irreducibles.

Restrict the vector to \(V_9\oplus \langle k,\ell\rangle\). A \(-2\) slot of \(\Lambda^j V\) is \(\ell\otimes\Lambda^{j-1}V_9\); using \(j\le5\) up to duality, it has a Spin(9) scalar only at \(j=1\). Thus all the permitted \(Y_5\) lie in the indicated vector-copy slots. A particular vector copy here still needs \(q_0\)-closure; this screen alone does not identify the multiplicity or amplitudes.

## Polynomial multiples and the local closure equations

For any active label \(i\), the coordinate \(\lambda^i\) and the odd coordinate \(\theta^i\) are fixed by the entire null-rotation subalgebra on functions. For the already pinned cubic source \(F\) we have \(q_0 F=0\), since \(q_0 y_6=0\), and \(\mathcal N_e^3 F=0\) for every \(e\), by the covariant spectator and the exact metric-gauge identity. It follows that
\[
 Z_7^{\,i}=\theta^i F,\qquad
 q_0 Z_7^{\,i}=\lambda^i F,\qquad
 \mathcal N_e^3 Z_7^{\,i}=0
 \quad\text{for all }e .
\]
The top is zero because the added theta is active and \(y_6\) has at most five radical thetas. The extra index \(i\) makes this a compact-covariant **family**, not a single compact scalar solution for the unmultiplied problem. It proves exact polynomial relations for the multiplied source. Equivalently, after inverting one fixed active coordinate the rational local tensor
\[
 Z_7=\frac{\theta^i}{\lambda^i} F,\qquad Y_5=0
\]
solves both first closure equations and all nine cubics with the correct top. Using a single chart is not the requested global polynomial solution and does not give global compact covariance. The restriction \(Y_5=0\) here simply gives a homogeneous source sector; it is not used to exclude any allowed lower-degree freedom.

There is also no obstruction on the reduced active-zero plane itself. Set all active lambdas to zero. Then \(M_k=0\); \(y_6\) has four radical lambdas and just one radical theta. The polynomial restriction \((\Theta y_6)|_{\lambda_{\rm act}=0}\) is already joint-cubic, has zero pinned top, and has \(q_0\)-image \(F|_{\lambda_{\rm act}=0}\). It is compact invariant on that plane. This gives a closed pair on the reduced slice, not an extension of its Taylor coefficients off that plane.

Thus, in the enlarged polynomial quotient allowing tensor coefficients before imposing the compact-scalar selection, the unmultiplied source class modulo \(q_0\) of the zero-top cubic space is annihilated by every active coordinate. Any actual obstruction survives only in the active-zero support, and is invisible both to nonzero-active localizations and to restricting these equations to the reduced active-zero plane. These two tests do **not** show absence of a torsion class in the global cokernel: restriction of the image need not recover its intersection with the ideal of that plane. The missing check is an actual global polynomial preimage for \(F\) with the compact constraint and the allowed vector-valued \(M_kY_5\) contribution, or a functional on that cokernel. No determinant growth estimate, numerical fit or individual-direction solve was used.

This reduction leaves the full gauge and Euler exactness questions unchanged. Even a globally closed pair would still have to be shown to come from \(d_kv\).
