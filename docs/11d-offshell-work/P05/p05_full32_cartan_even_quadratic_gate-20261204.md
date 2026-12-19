# The pinned plus sign is even; a bounded quadratic row

**Result.** The archived plus orientation is exactly even right Fock parity. The geometric wave packet therefore reduces to **18 labels in nine diagram pairs**. The corresponding \(4C_2\) eigenvalues are \(85,117,133,165,189,221,253,285,357\), one diagram pair per value within the eligible packet. The literal residual quadratic action is bound on the true generic ideal/gauge quotient. A single degree-one Krylov read was reduced to a sparse, genuine degree-four evaluation row; its first missing input is the literal divided-normal jet, not a further Casimir or gauge rank calculation. No eigenvalue has been selected for the retained wave.

## Orientation over the actual field

Use the physical \(p=k-2\delta\ell\) with \(k\cdot\ell=1\) and the signed right metric \(\operatorname{diag}(-\delta h,-h)\) in radical/active order of the [signed volume receipt](p05_full32_cartan_pinned_theta_eigenlifts-20261204.json). Take the unit compact spacelike plane with Clifford matrices word \(0/2\) and \((\text{word }2+\text{word }7)/2\). For their product \(J_0\) the infinitesimal label rotation is \(J_0/2\). The checker verifies \(J_0^2=-1\) and **identical** sixteen-by-sixteen blocks. In each constant block the skew form \(J_0g_{\mathrm{right},0}^{-1}\) has Pfaffian \(+1\) in the archived orientation. Restoring the \(\delta\) in the radical metric gives the full Pfaffian \(\delta^{-8}\).

A \(2\pi\) compact rotation lifts to spinor-index \(-1\). In the right Clifford spin lift, its sixteen orthogonal plane factors are the normalized plane volumes; their product is the oriented 32-volume times this Pfaffian. This gives \(B/\delta^8\), not its negative. In a geometric \(D_5\) Fock polarization the chosen isotropic sixteen is a half-spin representation of determinant one. The central spin element \(-1\) acts there by \(-1\) and fixes the determinant-normalized vacuum, hence acts on its exterior degree \(j\) by \((-1)^j\). The identity with \(B/\delta^8\) holds already over \(K=\mathbb Q((\delta))\), even though the Fock identification may be made after scalar extension. Neither the central involution nor the nine scalar values need a ramified square root. Diagram conjugation preserves each of the nine eligible pairs. Other labels sharing one of these quadratic eigenvalues do not affect interpolation **on the already eligible cyclic span**, and the nine values are not a selector for the whole even ambient space.

## Literal residual operator

Let \(n=k+2\delta\ell\), \(n^2=4\delta\). Use nine mutually orthogonal transverse vectors \(u_a\) of norms \(\eta_a=\pm1\) from the archived Clifford basis. The 45 momentum-fixing two-plane generators linearly span the little Lie algebra over \(K\). For orthogonal frame vectors \(v_i,v_j\), the label matrix is \(\Gamma(v_j)\Gamma(v_i)/2\). The checker uses these precise matrices and verifies coefficientwise the fixed-slash commutator and skewness for the right Clifford form.

Rather than subtracting two expanded theta operators, use the identity \(M=J-L=\rho_\lambda+L_{\rm right}\): the theta orbital spin action is the sum of the left and right Clifford implementers (there is no trace scalar), and \(\rho_\lambda\) is the contragredient coefficient action. In the literal right Clifford algebra,
\[
 L_{\rm right}(A)=\tfrac14\sum_i R(Ae_i)R(e^i).
\]
The checker constructs its signed Laurent list for each generator and verifies \([L_{\rm right}(A),R_t]=R(Ae_t)\) on all charge labels, using the actual paired metric. The coefficient action cancels this bracket in \(d=\sum\lambda_iR_i\). Thus \(M\) commutes with the differential, preserves the original coefficient ideal and genuine ideal gauge, acts on the contraction kernel for the stabilizer of \(p\), and commutes with the right-volume sign and with the physical left charges. This binds an operator on the actual generic quotient after relative gauge elimination. It is not an assumption that an arbitrary coefficient projection descends.

For the active-Morita compact-scalar cyclic span the compact residual Casimir is 18: all three radical spin types \(44,84,128\) have that same eigenvalue, and the full central quadratic operator commutes with the compact action. In this span the long-root-normalized operator is therefore
\[
 4 C_2=72-\delta^{-1}\sum_{a=0}^8 \eta_a M_{a,n}^{\,2}.
\]
The nine \(M_{a,n}\) are integral in the Laurent implementation. The single possible pole in this formula belongs to the quadratic action, not to the chosen eigenlift; a central projector must still be followed by lattice saturation. Its matched equation action is the same quadratic action, with opposite right-volume sign because \(d\) is odd for that volume. Eight Lagrange factors suffice for a single eigenvalue on the nine-bin eligible span.

## One bounded support attempt and its blocker

Transpose the single factor \(4C_2-85\) against the weight-zero, radical-lambda-degree-two component of evaluation at the archived gravitational point \(e_0+e_7+e_{24}+e_{31}\), with right active mask 1 and packed radical mask 65431. This is a genuine degree-four \(\lambda\) functional: it is a graded component of evaluation on the gravitational cone, not a free-polynomial coordinate assumed to descend through the vector relations. The lone test uses 4,605 transitions and leaves 587 raw stencil terms at shifts \(-1,0,+1\) with counts \(268,265,54\). The constant read asks for exactly **265 order-zero and 268 order-one raw jet entries** (or their indicated derivative contractions). The receipt gives the whole sparse row, including the first required term: order zero, lambda word \((0,0,11,31)\), active mask 129, dual radical mask 65439, with coefficient \(-4\). The sum of these raw coefficient reads is well-defined on the degree-four quotient; individual monomial coordinates require a common representative.

The input must be the literal \(y=(d(x+\mathcal Jx))/\delta\) on the divided-normal lattice, not just the named ordinary first-normal cohomology class. Orders zero and one are identical to those of \(d(x)/\delta\) by the signed valuation audit. With \(x=w-\delta h\), \(d=d_0+\delta d_1\), they are
\[
 y_0=d_1w-d_0h_0,\qquad y_1=-d_1h_0-d_0h_1.
\]
The saved membership and sign receipts bind the exact gauge combination and prove that an integral compact-equivariant coefficient-only section exists, but they do not store a literal representative of these equation jets or a jet readout at the 533 required slots. This is the first missing map; the bounded stencil stopped before physical contraction. The needed continuation is a coefficient-section read of \(h_0,h_1\) on the saved \(w\), then the displayed two ambient equation jets evaluated by this one stencil. There was no replay of prior gauge solves or mask enumeration. Even a nonzero generic value would rule out the whole chosen lift lying in a single eigenspace, not establish which saturated block retains the null wave.

[Signed operator and Krylov row receipt](p05_full32_cartan_even_quadratic_gate-20261204.json) · [Checker](../../../scripts/offshell11/p05_full32_cartan_even_quadratic_gate.py).
