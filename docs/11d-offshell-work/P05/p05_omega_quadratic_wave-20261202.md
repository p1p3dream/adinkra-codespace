# Quadratic wave on the highest transverse SU(2) root

2 December 2026. The analytic omega plus vector action reproduces the ordinary bosonic Euler symbol on the full highest-weight block for momentum components \(0,1,2,3,4,7\). The comparison preserves the previously fixed phases and scales. At \(p_7\ne0\) one six-dimensional Maxwell field and four scalars propagate with the same mass, positive physical bosonic residues, and no additional poles. The native fermion action has eight complex polarizations on the same simple pole; this is a pole and rank result, not a literal gravitino symbol comparison.

## Eliminate the candidate auxiliaries before comparison

Write \(q=\partial_7\), \(E=\partial^{++}\), \(T=-i(\vartheta\Gamma^m\vartheta)\partial_m\), and \(X^{++}=(E+T)B-qV^{++}\), with \(m=0,\ldots,4\). The action is \(\kappa\int(X^{++})^2/2\) plus the Abelian vector kinetic in the conventions of [Kuzenko and Linch, Eqs. (2.34), (3.22) and Appendix A](https://arxiv.org/pdf/hep-th/0507176v5). The [normal-action calibration](p05_omega_first_fermion-20261202.md) fixed \(K_V=8\kappa M\) using the actual gauge scalar \(b=e^7\wedge\omega\), not the complex seed containing both \(b_7\) and \(b_8\). Here \(M\) is the top Berezin moment. Dividing out the common archive factor \(-4\) gives \(K_V=2\): the \(a_2\) normal coefficient is \(4\) on \(p_0=1+s,\ p_1=1\), and a unit vector gives \(2K_V\) there.

Use the Grassmann-degree decomposition \(B=\sum_{\ell=0}^4 B_\ell\). The analytic Lagrangian is the degree-four part of \(X^{++}X^{++}\):
\[
 X_2^2+2X_0X_4+2X_1X_3,\qquad
 X_\ell=EB_\ell+TB_{\ell-2}-qV_\ell.
\]
In Wess-Zumino gauge \(V_0=V_1=0\) and \(EV_2=0\). The \(B_4,B_3\) equations impose \(E^2 B_0=E^2 B_1=0\). For charge zero this leaves only the harmonic singlet and triplet, \(B_0=b+t^{ij}u_i^+u_j^-\); for charge minus one it leaves only \(B_1=\vartheta^\alpha\chi_\alpha^i u_i^-\). On all other spins the double raising coefficients are nonzero, and the equations paired with the constraints determine the multiplier coefficients. The degree-two equation is
\[
 E^2 B_2=-2TEB_0,\qquad B_2=-T(t^{ij}u_i^-u_j^-).
\]
Here \(E^2\) is invertible from weight minus one to weight plus one for every spin present. These inversions are harmonic, not spacetime inversions. None can create a pole. The finite \(B_2\) solution is exact because \(EV_2=0\), not a truncation in \(q\).

The bosonic terms from the analytic square are
\[
 -\frac{K_V}{2}(\partial_m b-q a_m)^2
 -\frac{K_V}{2}(q\varphi)^2
 -\frac{K_V}{4}\partial_m t^{ij}\partial^m t_{ij}
 +\frac{K_V}{2}t^{ij}qX_{ij}.
\]
The singlet/triplet cross vanishes by the two-harmonic moment; the scalar/vector cross has a traceless spin bilinear. The two triplet gradient terms have relative weights \(-1/6\) and \(2/3\) after integration by parts. The vector auxiliary term is \(K_V X^{ij}X_{ij}/4\). Integrating the \(q\) in the mixed term by parts gives \(X=qt\) and leaves \(-K_V(qt)^2/4\); it does not require an inverse of \(q\). Adding the five-dimensional vector and scalar kinetic terms gives
\[
 {\cal L}_{\rm B,red}=
 -\frac{K_V}{4}F_{MN}F^{MN}
 -\frac{K_V}{2}\partial_M\varphi\,\partial^M\varphi
 -\frac{K_V}{4}\partial_M t^{ij}\partial^M t_{ij},
 \qquad M,N\in(0,1,2,3,4,7),\quad a_7=b.
\]
Contractions include the opposite root, as required by the real fields. Residual gauge in this sector is exactly \(\delta a_M=\partial_M\alpha\).

## Literal bosonic comparison and poles

The [charge anchor and triplet panel](six-auxiliary-panel-20261202.md) fix the old-to-native scalar insertion, in order:
\[
 (\sigma,H,(\bar z_3)^2,b_8)
 \ \longmapsto\
 (\varphi=i\sigma,\ t^{22}=H,\ t^{11}=(\bar z_3)^2,\ t^{12}=t^{21}=i b_8).
\]
Use \(C=a_M e^M\wedge\omega\) on the vector block, \(\omega=z_1\wedge\bar z_3\). The paired scalar weights are \(W=\operatorname{diag}(1,\frac12,\frac12,1)\), since the off-diagonal triplet entry occurs twice. The ten columns exhaust the bosonic weight: the symmetric metric contributes three columns and the three-form contributes seven. All \(21\) momentum coefficients of the \(10\times10\) normalized ordinary Euler block agree with the derived candidate, including the coefficients coupling the transverse gauge scalar to the vector. No scale or phase was fitted to those coefficients.

For real Fourier \(P=(p_0,\ldots,p_4,p_7)^\mathsf T\), set \(\eta_6=\operatorname{diag}(-1,1,1,1,1,1)\) and \(\Delta=P^\mathsf T\eta_6P\). The symbol is
\[
 -K_V\begin{pmatrix}
 \Delta\eta_6-(\eta_6P)(\eta_6P)^\mathsf T&0\\
 0&\Delta W
 \end{pmatrix}.
\]
The gauge line \((P,0)\) is the entire generic kernel. On \(\Delta=0\) the vector kernel has dimension five, hence four polarizations modulo the same gauge line. The four scalar polarizations are disjoint. Fix \(b=0\) on \(p_7\ne0\). With \(p=(p_0,\ldots,p_4)^\mathsf T\) the inverse blocks are
\[
 -\frac{\eta_5+pp^\mathsf T/p_7^2}{K_V\Delta},
 \qquad -\frac{W^{-1}}{K_V\Delta}.
\]
There is no factor \(p^\mathsf T\eta_5p\) in a denominator. The \(p_7^{-2}\) factor is from this gauge patch, not a wave pole. The gauge-fixed determinant is \(K_V^9p_7^2\Delta^8/4\). The positive-energy five-dimensional rest frame has \(p_0=|p_7|\): the time component has nonzero nondynamical entry \(K_Vp_7^2\), and differentiating the eight spatial/scalar entries in \(p_0\) gives \(2K_V|p_7|\operatorname{diag}(I_4,W)\). Thus all eight physical bosonic residues have the ordinary positive sign and the same five-dimensional mass squared \(p_7^2\).

## Fermions: native pole and rank

The only surviving omega term is \(\kappa(EB_1)(TB_1-qV_3)\) in the top component. For a canonical spin pairing \(J\), let \(B_m=J\Gamma^m\). The top coefficient of \(\vartheta^\alpha\vartheta^\beta(\vartheta^\mathsf T B_m\vartheta)\) is \(-2(JB_mJ^\mathsf T)_{\alpha\beta}\), with \(JB_mJ^\mathsf T=J(\Gamma^m)^\mathsf T\). Moving the odd coefficient past the second theta gives a minus sign and the harmonic mean is \(\epsilon_{ij}/2\). Combining this with the independently fixed first mixing and the vector kinetic gives native coefficients \(-iK_V/8,+iK_V/2,+K_Vq/2\) for the \(\chi,\Psi,\chi\Psi\) terms, respectively, in the common antisymmetric-spin contraction. These are coefficients in the native complex coordinates; they do not compare physical fermion residue signs in a transported gravitino frame.

Rescale \(\chi=2\lambda\) based only on these coefficients. With \(D=(\Gamma^m)^\mathsf T\partial_m\) and the common nondegenerate pairings suppressed, the first-order operator for each isospin component is
\[
 {\cal D}=\begin{pmatrix}-iD&q\\q&iD\end{pmatrix},\qquad
 {\cal D}^2=(\Box_5+q^2)I .
\]
The off-diagonal Euler entries are equal by Grassmann integration by parts. On \(p_7\ne0\), eliminating \(\Psi\) through the upper block gives exactly \((\Box_5+q^2)\lambda/q=0\), and \(\Psi=iD\lambda/q\). This gives four complex components per isospin component, eight on the root, with normal elementary order one. There are no Wess-Zumino residual fermion gauge directions and no additional fermion poles. A one-sided reversal of the mixed block gives \(\Box_5-q^2\) and fails.

## Replay and scope

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_omega_quadratic_wave.py --candidate-only
    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_omega_quadratic_wave.py

The first path does not open the ordinary Euler arrays. Two full runs were byte-identical. [Full receipt](p05_omega_quadratic_wave-20261202.json): 16d30813e89dd28f384082722b2bcffc4de055d97aac78fc141b088c86c808e4.

This is an exact quadratic result on one root, for the indicated six momentum axes. It is not an all-root or eleven-dimensional Lorentz lift, not a full fermionic comparison modulo the old actual gauge, and not an off-shell closure or irreducibility result.

**Independent read-only review:** The finite-q harmonic elimination holds for regular harmonics and uses no inverse spacetime derivative. The inverse in the b=0 gauge is a patch calculation requiring q≠0. At q=0 the unfixed Maxwell symbol, not the displayed inverse, governs the limit. The reviewer found no issue with the scoped bosonic normal signs or native fermion simple-pole count; neither establishes a fermionic residue sign.
