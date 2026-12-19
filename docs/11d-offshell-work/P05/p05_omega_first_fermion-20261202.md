# First fermion coupling of the real analytic omega shift

2 December 2026. This is the bounded first-order test of the candidate in the [five-dimensional slice note](six-hyper-and-first-transverse-coupling-20261202.md), not a new transformation fit. The action produces a definite hyperino-gaugino mixing and sources the vector auxiliary. The two-polarization scalar/vector curvature ratio passes. The absolute mixed \(Q_4H\) coefficient still requires a component intertwiner.

## Derivation within the candidate action

Take one real shift channel, with its real partner treated the same way. Write \(q=\partial_7\), \(X^{++}=D^{++}B-q V^{++}\), and \(S_B=(\kappa/2)\int d\zeta^{(-4)}(X^{++})^2\), plus the separate Abelian vector kinetic with coefficient \(K_V\). Since \([q,D^{++}]=0\), the prescribed analytic gauge laws annihilate \(X^{++}\) before any field equation. Use the analytic-coordinate, vector Wess-Zumino, and component conventions of [Kuzenko and Linch, Eqs. (2.18), (2.34), (3.22) and Appendix A](https://arxiv.org/pdf/hep-th/0507176v5), with the gauge parameter sign chosen to give \(\delta a=d\alpha\).

Write \(\vartheta=\theta^+\), \(J=\operatorname{diag}(\epsilon,\epsilon)\), \(\epsilon_{12}=1\), \(\vartheta^2=\vartheta^{\mathsf T}J\vartheta\), and \(M=\int d^4\vartheta\,\vartheta^1\vartheta^2\vartheta^3\vartheta^4\) in the common measure. The lowest free harmonic fields of \(B\) are \(b+t^{ij}u_i^+u_j^-\) and \(\vartheta^\alpha\chi_\alpha^i u_i^-\), with \(t^{ij}=t^{ji}\). These are the harmonic kernels of the degree-preserving \((\partial^{++})^2\) on the charge-zero and charge-minus-one coefficients, respectively. At first order in \(q\), an interaction can be evaluated on the zeroth-order auxiliary solution: the correction to an eliminated auxiliary multiplies its zeroth-order Euler equation.

The first-order action is \(-\kappa\int D^{++}B\,qV^{++}\). Inserting the degree-one \(D^{++}B\) term and the degree-three vector term \(4\vartheta^2\vartheta^\beta u_j^-\Psi_\beta^j\) gives
\[
 S^{(1)}_{\rm fermion}
 =4\kappa M\int d^5x\,\epsilon_{ij}J_{\alpha\beta}
                    \chi_\alpha^i\,q\Psi_\beta^j .
\]
Here and below the suppressed integration in the transverse coordinate and contraction of paired root channels are common. Odd coefficients are placed to the right of the Grassmann monomials; moving \(\chi\) past the degree-three monomial supplies the sign. The exact moments are \(\langle u_i^+u_j^-\rangle=\epsilon_{ij}/2\) and the top coefficient of \(\vartheta^2\vartheta^\alpha\vartheta^\beta\) is \(2J_{\alpha\beta}\). The degree-zero term \(t^{ij}u_i^+u_j^+\) against the degree-four vector term gives \(+4\kappa M\int t^{ij}\,q X_{ij}\). Here \(X^{ij}\) is the vector auxiliary, distinct from \(X^{++}\).

The analytic derivative adds \(K=-i(\vartheta\Gamma^m\vartheta)\partial_m\); this gives the singlet combination \(db-q a\). The trace pairing on traceless symplectic-self-transpose gamma matrices gives top coefficient \(-2\operatorname{tr}(\Gamma^m\Gamma^n)=8\eta^{mn}\) for the product of the two bilinears, using \(\{\Gamma^m,\Gamma^n\}=-2\eta^{mn}\) in the source. Thus the singlet kinetic is \(-K_b(db-q a)^2/2\), with \(K_b=8\kappa M\). For a pure triplet the free \(\vartheta^2\) coefficient is \(-Kt^{ij}u_i^-u_j^-\). The two contributing harmonic contractions are \(-1/6\) and \(2/3\) times the triplet norm after spacetime integration by parts, giving kinetic weight \(1/2\) relative to the singlet on \(t^{ij}t_{ij}\). The checker tests these integration factors without using the target \(Q_4H\) coefficient.

## Independent ordinary kinetic and two curvatures

Use the gauge embedding \(C=(a+b e^7)\wedge\omega\), \(\omega=z_1\wedge\bar z_3\), so \(b\) is the unit polarization \(b_7=e^7\wedge\omega\). It is **not** the full complex six seed \(A=-b_7+i b_8\), where \(b_8=e^8\wedge\omega\). Both \(b_7,b_8\) are orthogonal and have the same normal-action pairing as the two transverse vector polarizations. Reading the authenticated ordinary Euler arrays, the normal pairings for \(H,A,\sigma,a_2,a_3,b_7,b_8\), with the common \(-4\) factor left in, are \((-8,-32,-16,-16,-16,-16,-16)\). Hence \(K_b/K_V=1\) for the specified unit gauge map. This comparison does not require a fermion rescaling. The native first-order fermion and triplet-auxiliary coefficients are then \(K_V/2\).

Set \(c_\sigma=(-Q_0+iQ_3)/4\). The old transverse curvature of \(\partial_7 Q_4H\) equals that of \(Q_{c_\sigma}\sigma\) directly in the source arrays. For \(a_i=e^i\wedge\omega\), the prescribed comparison charge is \(-\Gamma_i c_\sigma\) in the old Clifford convention. It gives exactly the same curvature on \(i=2\) and the non-collinear holdout \(i=3\); the latter is \((Q_1+iQ_2)/4\), not a fit. Both detect reversal of the comparison charge. The vector multiplet has unit-magnitude scalar/vector Clifford ratio: Eqs. (2.3), (2.4), (2.6), and (A.8) give spinor blocks proportional to \(-\Gamma(k)\varphi\) and \(-\Gamma(k)\Gamma(a)\) for transverse \(a\). The relative transfer from one unit vector axis to the other is \(-\Gamma_3\Gamma_2\) with the paper's negative Clifford sign, or \(+\Gamma_3\Gamma_2\) in the old convention. This relative ratio and the equal independently measured scalar/vector kinetic weights pass. No absolute phase between the two fermion frames has been inferred from their agreement.

## Remaining ambiguity and scope

In the literal off-shell superfield law the vector charge acts on \(V^{++}\), not \(B\); the Wess-Zumino compensation of \(V^{++}\) is fixed by \(V^{++}\). There is no direct off-shell \(H\)-to-vector-fermion arrow by varying the action. The induced arrow after eliminating the vector auxiliary is more specific: the \(K_V X^{ij}X_{ij}/4\) term and the mixing above imply \(X^{ij}=q t^{ij}\), integrating \(q\) by parts. The symmetric isospin part of the gaugino law is \(D_\alpha^{(i}\Psi_\beta^{j)}|=-J_{\alpha\beta}X^{ij}\). The resulting term on a putative \(H\) insertion therefore depends on the signed triplet \(t^{ij}(H)\) in the same charge frame used for the vector spinor.

The kinetic and gauge check fixes the singlet normalization and can fix the length of a pure triplet \(H\) image, but not that triplet tensor. For example \(I_2/\sqrt 2\) and \(i\sigma_1/\sqrt2\) are equal-norm real isotriplets under the symplectic reality convention. They send the same test isospinor to different vectors, while leaving the singlet gauge and kinetic tests unchanged. This is freedom under those tests, not a claim of freedom after a complete common charge intertwiner. The earlier two-oscillator state map does not place \(H\) in this harmonic triplet basis or join the vector auxiliary law to the normalized ordinary gravitino curvature on the same charge frame. A signed component map must do that independently. None was fitted to \(\partial_7 Q_4H\). Thus the native first mixing and relative curvature ratio are certified, but an absolute \(-1/4,i/4\) comparison from the candidate action remains open.

Replay with:

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_omega_first_fermion.py

[Receipt](p05_omega_first_fermion-20261202.json): 46d31dfc2ae276ffcac354db305087dc9742d67c12eadd35ff0fec7b2dd638f6. No existing slice or tilt checker changed. No broader off-shell or wave-completion claim.
