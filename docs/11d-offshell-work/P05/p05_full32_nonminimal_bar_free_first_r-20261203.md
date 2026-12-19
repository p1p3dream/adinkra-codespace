# First r-degree of the bar-free section with the full gauge image retained

**Result.** The metric's raw fourth-power obstruction does not give a first-r-degree obstruction in the full bar-free representative sector. The first genuine metric Jordan relation is already the third power. Its ordinary gravitino projection has an explicit preimage in the ambient spectator-spinor Hom space. This is not a solution to the charge-linear lifting condition: the preimage must come from evaluation of a charge-linear map on the actual minimal quotient. Below is the exact residual membership problem, including its full freedom. No all-r or all-polynomial covariance claim follows.

## Exact quotient, not a truncated gauge problem

Write \(Z=A^3\), \(G=d_k A^2\), \(W=Z/G\), \(P=\ker d_k/G\), and \(U=W/P=Z/\ker d_k\). In this note \(p_U:Z\to U\) and \(q:W\to U\) are the actual quotient maps. Consider classes admitting a representative with **no barred lambda coefficients**, in the full polynomial nonminimal quotient by \(Q_k B^2\).

On such a representative \(Q_k=d_k\), coefficientwise with the exterior sign. At any positive r-degree the only bar-free kernel of the class map is \(d_k\)-closed: necessity follows from \(Q_k^2=0\), and sufficiency follows from the barred-Euler homotopy \(h/N\) in the **full**, not bar-free, parameter space. In particular the positive first-r coefficient is \(U\) with each of the 32 independent r labels. Independence can be tested using radial tangent vectors on the barred cone: a constant one-form zero on those vectors annihilates the whole cone, which spans the barred spinor space. This test is on polynomial forms, or equivalently on their complexification from the conjugate contour. No replacement of the true gauge by only bar-free parameters is made.

Use left r order. Writing the first two pieces of a would-be section as
\[
 s(w)=w+\tfrac12\sum_j r_j T^j(w)+(\text{higher r-degree})
\]
with \(T^j:W\to U\) odd, the exact first-r condition from the corrected charge \(\widehat S_i=S_i+r_i/2\) is
\[
 T^j S_i+S_i T^j=\delta_i^j q.
\]
The minus sign in the derivation comes from \(S_i(r_jy)=-r_j S_i y\). Label \(T\) by a covector \(\alpha\) on the charge spinor space, and put \(\Theta_\alpha=m_{\alpha(\theta)}\). The corresponding little-group condition for the coefficient map is covariance with the dual spin action on its spectator \(\alpha\). No higher-r correction influences these necessary first-r equations.

## All first-r charge freedoms, including the prescribed gauge restriction

Rather than choose a lift of a particular metric class, pull \(T\) back to the raw \(Z\) and subtract the canonical theta multiplication:
\[
 F_\alpha(x)=T_\alpha([x])-p_U\Theta_\alpha x .
\]
The charge equation is **equivalent** to \(F\) being odd charge-linear on \(Z\) (anticommuting with the odd generators). For \(g=d_k\beta\in G\) it must satisfy
\[
 F_\alpha(g)=-p_U\Theta_\alpha g=-p_U\big(\alpha(\lambda)\beta\big).
\]
The last identity uses \(\{d_k,\Theta_\alpha\}=m_{\alpha(\lambda)}\); changing the true parameter \(\beta\) by a closed parameter cannot change this class. Conversely any charge-linear extension of this prescribed gauge map gives a solution of the first-r charge equation. For instance, a raw charge complement \(\rho\) supplies \(T_{0,\alpha}(w)=p_U\Theta_\alpha\rho(w)\), without asserting rotation covariance. Hence the entire freedom is addition of odd charge-linear maps on \(W\) with the indicated spectator. All these statements are identities before evaluating a component; there is no fixed gauge representative assumption.

Both \(\Theta\) and \(p_U\) are geometrically covariant. Thus the remaining first-r problem is to extend the gauge restriction by a single \(F\) commuting with the little group, using the dual spectator action. After compact averaging the nine infinitesimal equations transform as the transverse 9. Equation zero for one nonzero transverse direction on a **compact-equivariant** candidate implies zero for the others, since its compact orbit spans the 9. A correction tested only on one column need not be such a candidate.

## What the literal metric Jordan relation detects

Use the same nonisotropic transverse \(e\) as in the [raw-lift obstruction](p05_full32_nonminimal_null_rotation_raw_lift-20261203.md), with \(Nk=0,\ N\ell=e,\ Ne=-k\). Let \(x=\Phi(\ell\otimes\ell)\) and \(w=[x]\). With \(\odot\) denoting the sum of the two tensor orders,
\[
 N^2 w=2[\Phi(e\otimes e)],\qquad
 N^3 x=-3\Phi(k\odot e)\in G,\qquad N^3 w=0 .
\]
Thus the relevant raw gauge output is the **third**, not just the fourth, power. On a spectator-spinor function \(B\) let \(\mathcal N B=N_U B-BN_{\rm spin}^\vee\), using the covariant identification of the dual spectator with a spinor via charge conjugation where convenient. Any covariant \(F\) must obey the exact column test
\[
 \mathcal N^3 F(x)=b_3,\qquad
 (b_3)_\alpha=-p_U\Theta_\alpha\big(-3\Phi(k\odot e)\big).
\]
This equation does not use a chosen field lift for \(w\). For any particular charge-linear extension \(F_0\) of the gauge restriction, the allowed differences of its value at \(x\) are exactly
\[
 {\cal R}_w=\{\,L(w):L\in\operatorname{Hom}^{\rm odd}_{\mathscr C}
                  (W,\operatorname{Hom}(S^*,U))\,\},
\]
with charge action on the value slot and the spectator treated as an external label. Compact-equivariant differences can be imposed when requiring a compact-equivariant family. The residual \(b_3-\mathcal N^3F_0(x)\) must lie in \(\mathcal N^3{\cal R}_w\); its class does not depend on the starting extension. Over one active matrix corner \({\cal R}_w\) can equivalently be computed by expressing the finitely many active components of \(w\) in a free radical-word basis and applying those exact words to the possible generator images. Replacing \({\cal R}_w\) by the whole spectator Hom space is a relaxation.

### An explicit pass of the ambient ordinary gravitino projection only

The [filtered equivariant left retraction](p05_full32_nonminimal_null_rotation_raw_lift-20261203.md) gives a map from \(U\) to \(C_3/\ker E\). On \(\Psi\Theta_\alpha\Phi(h)\) for a metric tensor \(h\), the gravitino output can come only at internal degree 7: the degree-zero metric inclusion has weight 6, theta multiplication raises it by one, and all momentum corrections in the inclusion or retraction raise weight by at least two. Thus this projection is an ordinary constant Spin tensor in \(h,\alpha\), even at fixed \(k\). The relevant output parity is that of the gravitino. After writing the spectator as \(\epsilon\) by charge conjugation, its possible terms are \(c\,h_{\mu\nu}\Gamma^\nu\epsilon\) and a trace term. Indeed the Clifford decomposition of spinor endomorphisms permits only the vector contraction in a symmetric traceless \(h\) times a free vector index; the three-form contraction antisymmetrizes the two symmetric indices. This conclusion does not choose the coefficient \(c\) or the trace normalization.

For \(h=-3 k\odot e\) the trace is zero. Modulo actual gravitino gauge \(k\otimes S\), the projected output is \(-3c\,e\otimes\Gamma_k\epsilon\); for \(h=6 k\otimes k\) the entire analogous output is gauge. In the **ambient** Hom space the third-power column does have a preimage. In fact set
\[
 B_0(\epsilon)=\ell\otimes\Gamma_\ell\epsilon,\qquad
 M=N_{\rm spin}=\Gamma(e)\Gamma_k/2 .
\]
The exact identities \(M^2=0\) and \(M\Gamma_\ell M=\Gamma_k/2\) give
\[
 \mathcal N^3 B_0=-3\, e\otimes\Gamma_k\epsilon
     \quad\bmod k\otimes S .
\]
One way to see it is that on the gravitino quotient \(N_U^3=0\), \(N_U^2(\ell\otimes\zeta)=2e\otimes M\zeta\) modulo gauge, and the spectator's square is zero. The literal gamma checker verifies this evaluation. The sign of \(B_0\) can of course be reversed for the minus in \(b_3\). This certifies ambient component membership for the gauge contribution, not membership of the full column or of a particular choice of charge-linear extension.

The remaining first-r bottleneck is to evaluate \(F_0(x)\) and \({\cal R}_w\) with the **actual** free radical-word coordinates of the metric class, then test the residual in \(\mathcal N^3{\cal R}_w\) on all coefficients, or give a direct simultaneous charge-linear extension of the gauge restriction. The ordinary projected preimage \(B_0\) is not an asserted lift of an element of \({\cal R}_w\). No rank of that literal evaluation space, common \(T\) family, or exclusion of the bar-free sector is claimed. This is a first-r computation in the genuine polynomial gauge quotient, not an exponential count truncation.

[Exact gamma and metric receipt](p05_full32_nonminimal_bar_free_first_r-20261203.json) |
[Small checker](../../../scripts/offshell11/p05_full32_nonminimal_bar_free_first_r.py).
