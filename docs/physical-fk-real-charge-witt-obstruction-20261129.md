# A real projective charge-space obstruction to algebraic auxiliary completion

29 November 2026. Component action lane. This is not a claim about the independent frozen physical F/K construction.

## Statement and scope

There is no finite real polynomial completion with all of the following properties:

1. The original linearized 11D component fields, ordinary gauge images, and old-to-old supercharge blocks are fixed. Supersymmetry acts linearly in the 32 real charge parameters.
2. All new fields lie in finite free, unconstrained even and odd modules \(A_B,A_F\), with no new gauge image or action of old gauge parameters on auxiliary fields.
3. The real quadratic action has no old/auxiliary kinetic mixing. The old kinetic blocks are the certified linearized component operators; the auxiliary Hessians \(A\) and \(D\) are constant and nondegenerate, with \(A^{\mathsf T}=A\) and \(D^{\mathsf T}=-D\).
4. The transformations preserve the action and close strictly to translation on the actual gauge quotient over \(\mathbb R[p_0,\ldots,p_{10}]\). No Euler equation, null reduction, or inverse momentum is used.

No upper derivative bound, auxiliary field count, Lorentz irrep inventory, or positivity assumption on \(A\) is used. In particular, allowing the quadratic old-boson source does not rescue this class. The [kinetic-mixing corollary](physical-fk-kinetic-mixing-witt-corollary-20261129.md) allows polynomial mixing and changed old arrows while retaining the effective old action and the actual gauge. Auxiliary gauge or constraints and different reality conditions are not covered.

## Literal inputs

Let \(B_x:F\to B\) denote the old fermion-to-boson block for a real charge \(x\), and \(F_x(p):B\to F\) the old boson-to-fermion block, homogeneous of momentum degree one. The first is the archived BF; the second is the archived six_FB divided by six. Let \(K_B(p),E(p)\) be the old even and odd kinetic blocks, homogeneous of degrees two and one respectively. Choose \(p_*=e_0\), not a null evaluation. Write \(\kappa(x)\) for the scalar in \(Q_x(p_*)^2=\kappa(x) I\). The archived translation coefficient gives \(\kappa(x)=\|x\|^2\).

At \(p_*\) the actual gauge quotients \(\bar B,\bar F\) have dimensions 175 and 320, with gauge ranks 56 and 32. On these quotients,
\[
 B_x F_x(p_*)=\kappa(x) I_{\bar B},\qquad
 K_* B_x=F_x(p_*)^{\mathsf T} E_*,
\]
where \(K_*=K_B(p_*)\) and \(E_*=E(p_*)\) are symmetric and nondegenerate. The adjoint identity uses the formal adjoint \(T^\dagger(p)=T(-p)^{\mathsf T}\); evaluating the homogeneous odd operator accounts for the sign change. In archive units, \(K_4=4K_*\) is \(-K_{\rm raw}\) on the metric and \(-2K_{\rm raw}\) on the three-form. The replay checks \(3K_4 B_a=2\,{\rm six\_FB}_a^{\mathsf T}E_*\). The normalized bosonic operator has inertia \((174,1)\) and the fermionic operator has inertia \((288,32)\) on the respective quotients. A common action scale reversal changes the sign of the obstruction, not its nonvanishing.

These inputs were replayed against the archives: all 528 charge pairs at \(p_*\), all 32 old adjoint blocks, and explicit gauge descent. The replay checks 16,170,000 bosonic closure cells, 1,792,000 adjoint cells and 752,640 gauge descent cells, with an integer absolute arithmetic bound of 8,040. Exact rational congruence computes the signatures. Reversing the adjoint sign or inserting spurious off-diagonal translation produces a residual. [Replay script](../scripts/fk/seal_component_real_charge_witt_obstruction.py); [input receipt](../results/component_euler_action_signature_20261129/real-projective-witt-obstruction-exact.json). The replay verifies inputs, not the topological argument below.

## 1. The auxiliary first jet gives a constant signed bundle class

Use \(L:A_B\to F\), \(R:A_F\to B\) for the new-to-old blocks, and \(M^F:F\to A_B\), \(M^B:B\to A_F\) for their partners. All blocks below refer to the same charge \(x\). The subscripts \(0,1\) denote the constant term and the linear term evaluated in the direction \(p_*\), respectively. Action adjointness gives
\[
 M^F=-A^{-1}L^\dagger E=O(p),\quad
 M^F_1=-A^{-1}L_0^{\mathsf T}E_*,
 \qquad M^B=O(p^2).
\]
The last fact uses only the homogeneity of \(K_B\) and invertibility of \(D\), not a constant \(R\) or a prohibition of the quadratic source.

Let \(U:A_F\to A_B\) and \(V:A_B\to A_F\) be the constant auxiliary-to-auxiliary arrows. The constant auxiliary block of \(Q_x^2\) gives \(VU=UV=0\). On odd auxiliary inputs its linear term gives
\[
 V U_1+V_1U=\kappa(x) I_{A_F}.
\]
There is no \(M^B R\) contribution of degree one. Therefore \(\ker U=\operatorname{im}V\) for every \(x\ne0\). The action adjoint relation \(A U=-V^{\mathsf T}D\) gives equal ranks, hence \(\operatorname{rank}U=\operatorname{rank}V=\dim A_F/2\). In particular at the first generic size-admissible counts \((32{,}593,32{,}448)\), each of the two constant auxiliary arrows has rank 16,224. This is a necessary condition, not a construction.

The subspace \(I_x=\operatorname{im}U\) is isotropic and \(I_x^{\perp_A}=\ker V\). Both define continuous subbundles on \(X=\mathbb{RP}^{31}\): ranks are constant and changing the sign of \(x\) changes the signs of the matrices but not their kernels or images. Thus \(H=I^{\perp_A}/I\) is a nondegenerate real quadratic bundle. For a nondegenerate real symmetric bundle \(Z\), set \(s(Z)=[Z^+]-[Z^-]\) in \(KO^0(X)\), using its positive and negative subbundles. These classes do not depend on the choice of positive/negative splitting.

Choose fixed positive and negative subspaces \(A_B^\pm\) for the constant form on \(A_B\). Isotropy makes projection of \(I\) injective into both, with isomorphic images and opposite forms. Their sum splits off a hyperbolic summand; its orthogonal complement represents the reduction. Consequently
\[
 s(H)=([\underline{A_B^+}]-[I])-([\underline{A_B^-}]-[I])
\]
is an integer multiple of the trivial class. Its reduced \(KO\) class is zero. This conclusion survives any finite choice of auxiliary size or constant signature.

## 2. The same first jet forces a nonconstant signed class

On the timelike old quotient set \(W_x=\ker(B_x:\bar F\to\bar B)\). The old adjoint and closure identities give the orthogonal decomposition \(\bar F=\operatorname{im}F_x(p_*)\perp_{E_*} W_x\). The charge-linearity of \(F_x(p_*)\) identifies its image, as a quadratic bundle over \(X\), with \(\lambda\otimes\underline{\bar B}\), where \(\lambda\) is the tautological real line and its fiber uses the Euclidean charge norm. Indeed \(E_*(F_x b,F_x b')=\kappa(x)K_*(b,b')\). Let \(k\) denote the integer signature difference of the old bosonic quotient. Then
\[
 s(W)=256-k[\lambda].
\]

The auxiliary-to-old block of \(Q_x^2\) at the origin gives \(L_0U=0\) on odd auxiliaries, since \(F_x(0)=0\). On even auxiliaries it gives \(B_x L_0+R_0V=0\). Actual old gauge images vanish at \(p=0\). For \(z\in\ker V\), the projected vector \(L_0z\) in \(\bar F\) therefore lies in \(W_x\), and the map kills \(I\). The even auxiliary linear equation is
\[
 U V_1+U_1V+M^F_1L_0=\kappa(x) I_{A_B}.
\]
On cycles the first term lands in \(I\) and the second is zero. In particular \(M^F_1L_0\) preserves the cycles and induces \(\kappa(x)I_H\). It follows both that the induced map \(H_x\to W_x\) is injective and that
\[
 E_*(L_0 z,L_0 z')=-\kappa(x) A_H([z],[z']).
\]
Here and above, \(E_*\) kills the actual old gauge, so the expressions are well defined on that quotient. No old equation of motion was used.

At \(p_*\) the full odd charge is invertible on the actual quotient when \(x\ne0\). Parity equality gives \(\dim A_B-\dim A_F=320-175=145\). Odd origin exactness therefore implies \(\dim H=145=\dim W\), so the above injection is onto. Because \(L_0\) is charge-linear, it gives an isomorphism of bundles \(\lambda\otimes H\to W\) that reverses the quadratic form sign. Since \(\lambda^{\otimes2}\) is trivial, this implies
\[
 s(H)=-[\lambda]\,s(W)=k-256[\lambda].
\]

The twists are summarized below. Underlines indicate trivial bundles.

| Charge-linear arrow | Map over \(X\) | Relevant image or induced map |
|---|---|---|
| \(U_x\) | \(\lambda\otimes\underline{A_F}\to\underline{A_B}\) | \(I\) lies in the untwisted even bundle. Its two projections have the same class \([I]\). |
| \(V_x\) | \(\lambda\otimes\underline{A_B}\to\underline{A_F}\) | The kernel in untwisted even coordinates is \(I^{\perp_A}\). |
| \(F_x(p_*)\) | \(\lambda\otimes\underline{\bar B}\to\underline{\bar F}\) | Isometry onto the orthogonal complement of \(W\). |
| \(L_0(x)\) | \(\lambda\otimes\underline{A_B}\to\underline{\bar F}\) | Induces the anti-isometry \(\lambda\otimes H\to W\). |

Here \(k=173\), so the numerical signature of \(H\) is \(-83\), or inertia \((31,114)\). The integer signature agrees with the coordinate-charge tests; it is not itself a contradiction.

## 3. Contradiction and consequence

In reduced \(KO^0(\mathbb{RP}^{31})\), the class \([\lambda]-1\) has order \(2^{15}=32768\): the 15 integers in \(1,\ldots,31\) congruent to \(0,1,2,4\pmod8\) determine the exponent. See [J. F. Adams, *Vector Fields on Spheres*, §7, Theorem 7.4](https://www.math.ens.psl.eu/~benoist/refs/Adams.pdf). Therefore \(-256([\lambda]-1)\) is nonzero (of order 128). This contradicts the zero reduced class from the auxiliary action. The contradiction is shared across the charge space; it cannot be inferred from coordinate-charge inertia or two-charge spot checks.

The quadratic-source branch with the above action assumptions is closed by a scoped nonexistence proof, not by failure to fit a particular auxiliary inventory. Raising polynomial derivative orders or adding more auxiliary pairs within the same class does not reopen it. A component-action successor must change a stated assumption and rederive closure and action invariance for that changed architecture. The computation does not establish irreducibility or answer the unrestricted 11D off-shell existence question.

Independent review reconstructed the quotient from the component payloads, replayed both gauge descents and the 528 old bosonic closure coefficients, checked the kinetic normalization and inertias, and reviewed the bundle argument and the use of Adams's theorem.
