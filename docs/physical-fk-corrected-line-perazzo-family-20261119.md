# Split cubic origin bases have no corrected-line Rarita survivor

19 November 2026. The canonically gradient-compensated line of the corrected 77-column family has no Rarita curvature on a whole class of cubic origin bases, including null-trace examples whose Hessian is singular everywhere. The first uncurled metric equation already makes the literal gravitino an actual ordinary gradient on these bases. For nonzero trace, the full coupled curvature image is **exactly 120-dimensional**, all in the top-exterior four-form. For zero trace the curvature image is zero.

## Full cross-block family

Use a full-catalecticant graded cubic Gorenstein quotient of the eleven-momentum ring. In a linear split of its variables write its dual cubic as
\[
C(s,y)=\sum_{a=1}^r s_a Q_a(y)+C_0(y),\qquad r+b=11.
\]
The \(Q_a\) are quadratic in the \(b\) variables \(y\), and \(J(y)=(\partial Q_a/\partial y_j)\) has full column rank \(b\) over the free polynomial fraction field. Normalization of the cubic only multiplies Hessian entries by a common nonzero constant. In the split basis its Hessian is
\[
\mathcal C(x)=\begin{pmatrix}0&J(y)\\J(y)^{\mathsf T}&H(s,y)\end{pmatrix},\qquad x=(s,y).
\]
Full column rank requires \(r\ge b\), so \(r\ge6\). The \(s\)-subspace therefore contains an anisotropic direction: a totally isotropic subspace of the nondegenerate eleven-dimensional form has dimension at most five. In particular the actual quadratic form \(q(x)\) depends on \(s\) and cannot divide a nonzero polynomial in \(y\) alone. A nonzero full-column minor of \(J\) consequently stays nonzero over the fraction field of the null quadric. The full Hessian nevertheless has nullity at least \(r-b>0\) at every point.

## The first uncurled equation

The compensated metric is an actual gradient. As in the [literal Hessian reduction](physical-fk-corrected-line-cubic-hessian-20261119.md), contract the two symmetric slots of the degree-two uncurled equation with independent commuting variables \(x\). For each PBW coefficient it is
\[
\mathcal C(x)Y(x)=\Gamma(x)\psi(x),\qquad \Gamma(x)^2=q(x)I,
\]
with both tuples linear in \(x\). These equalities are in the **free** polynomial ring used to encode the coefficients, not in the truncated momentum ring.

1. The upper block gives \(J(y)Y_y(x)=\Gamma(x)\psi_s(x)\). Multiply by \(\Gamma(x)\) and reduce modulo \(q(x)\). Injectivity of \(J\) gives \(\Gamma(x)Y_y(x)=0\bmod q(x)\). Homogeneity then gives \(\Gamma(x)Y_y(x)=q(x)\epsilon_y\) for a constant spinor tuple. Cancel \(q(x)\) in the free polynomial ring to obtain \(Y_y=\Gamma(x)\epsilon_y\) and \(\psi_s=J(y)\epsilon_y\). Subtract this literal gradient pair.
2. The remainder satisfies \(J(y)^{\mathsf T}Y_s(x)=\Gamma(x)\psi_y(x)\). The pure degree-two part in \(s\) gives \(\Gamma(s)\psi_y(s,0)=0\). Since \(q(s)\) is not the zero polynomial, \(\psi_y(s,0)=0\).
3. In the equation that remains, take the coefficient along one anisotropic \(s\)-direction. The left side is \(J(y)^{\mathsf T}\) applied to a constant spinor tuple and the right side is a fixed invertible Clifford matrix times \(\psi_y(0,y)\). Thus \(\psi_y=J(y)^{\mathsf T}\epsilon_s\). Together with the already removed upper block this is exactly the cubic-base gradient \(p\epsilon\).

This establishes the gradient claim for \(\psi\). It does not say that the auxiliary parameter \(Y\) has no additional invisible kernel. Momentum grades zero and one use the free lower-degree polynomial relation, and every cubic vector-spinor is already an actual gradient by the perfect pairing \(p_i v_j=\delta_{ij}u\). The argument applies to arbitrary gravitino fields satisfying the first uncurled equation, not only to a particular sampled source.

With \(R_\psi=0\), the unchanged descendant forces the four-form into the exterior socle. The actual corrected line has cubic four-form \(u\,\tau\wedge B_0\) with trace covector \(\tau\). The [verified exterior-degree-17 source construction](physical-fk-corrected-line-generic-cubic-origin-20261119.md#exact-flux-and-potential-images) realizes every such top value and supplies the other actual gradient lifts. Exterior multiplication by any nonzero \(\tau\) has rank 120, including a null \(\tau\). This uses the source's literal \(B_0\) image, not just an ambient curvature dimension.

## Literal control

A six-plus-five integer example has trace \((1,1,0,\ldots,0)\), a cross-block \(5\times5\) unit minor, and an identically singular Hessian. The RTX 4090 reproduced ranks **11** for the catalecticant, **7,392** for the uncurled metric system, and **120** for the literal flux. The [sealed replay](../results/fk_eq40_20261031/physical-fk-corrected-line-perazzo-family-20261119/) binds the exact tensor, signed operands, independent 352 gradient pairs in this example, and device rank outputs.

Other exceptional cubics, arbitrary nonuniform coefficient modules, and the original frozen off-shell source gauge map remain separate. This excludes Rarita survivors in the specified origin class; it is not an off-shell \(F,K\) construction.
