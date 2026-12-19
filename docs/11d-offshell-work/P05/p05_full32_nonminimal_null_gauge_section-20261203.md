# The nonminimal projection splits modulo genuine gauge at fixed null momentum

**Result.** The bare inclusion fails, even modulo genuine gauge, on an explicit nonclosed minimal field. Nonetheless the projection onto the minimal **field quotient** splits simultaneously for all 32 regulator-corrected charges at a fixed nonzero null \(k\). The splitting is a linear map on the space of field classes. It uses projectivity of the actual minimal quotient, not a holomorphic-coordinate-linear chain section or an infinite power series. It does not assert Lorentz equivariance of a chosen splitting.

## Quotient and the bare-inclusion defect

Write \(A^j,B^j\) for the minimal and pole-free nonminimal cochains, respectively. Set
\[
 W_{\min}=A^3/Q_k A^2,\qquad W_{\rm nm}=B^3/Q_k B^2 .
\]
These are quotients of **all** fields, not just kernels of \(Q_k\). The projection \(\pi:B\to A\) sets \(\bar\lambda=r=0\) and commutes with \(Q_k\). The [corrected rigid charges](p05_full32_nonminimal_regulated_rigid_ward-20261203.md) are \(\widehat S_i=S_i+r_i/2\) with left multiplication by \(r_i\). They preserve the genuine gauge image, obey the same charge algebra as \(S_i\), and reduce to \(S_i\) under \(\pi\). The induced \(\pi_W:W_{\rm nm}\to W_{\min}\) is onto since bare inclusion is a section of vector spaces.

Take the pinned radical label \(0\) and \(X=\lambda_0^3\theta^0\). The defect of the bare inclusion as a map of representatives is \(r_0 X/2\); applying the actual Euler differential gives \(-r_0 Q_kX/2\). On \(\lambda=t(e_0+e_7)\), \(\bar\lambda=\bar t(\bar e_0+\bar e_7)\), the momentum multiplier vanishes, \(Q_kX=t^4\) and \(r_0=d\bar t\). This is a smooth pure-spinor ray away from its origin: the eleven vector quadratics vanish and the \((6,7)\) bivector equals \(8\) at \(t=1\), outside the Cartan singular locus in the [same cone conventions](p05_full32_nonminimal_polynomial_no_flux-20261203.md). The evaluated Euler of the defect is \(-t^4 d\bar t/2\), hence nonzero. No polynomial gauge parameter can make this defect \(Q_k\)-exact, because every such exact field is killed by \(Q_k\). This obstruction is to the **bare map**, not to every choice of lift.

## Why the actual minimal quotient is projective

At fixed \(k\), work over \(\mathbb C\) with the literal null supertranslation algebra. Its charge algebra \(\mathscr C\) is the graded tensor of the split active Clifford algebra \({\rm Mat}_{256}\) and the exterior algebra on 16 odd radicals. The tensor is graded because each radical anticommutes with each active charge. Equivalently, let \(\chi\) be the even normalized active volume element, with \(\chi^2=1\), and set \(T_i=\chi S_{{\rm rad},i}\). These odd operators commute in the ordinary sense with the active matrix algebra and anticommute with one another. This untwists the tensor to the ordinary matrix algebra over \(\Lambda_{16}\). In particular it is finite-dimensional Frobenius: the top exterior coefficient pairs complementary words, and matrix trace is a perfect coefficient pairing. Its finite projective modules are injective. All splittings can be chosen even: average an ungraded module splitting with its conjugate by the source and target grading involutions.

Every \(A^j\) is projective over \(\mathscr C\). In the pinned split the radical charges are the 16 derivatives on the full \(\theta_{\rm rad}\) exterior factor. Ordered contractions of its top monomial give the regular exterior module. The active charges act only on the other theta factor, independently of the polynomial coefficient ring. Multiplying each odd radical by \(\chi\) in the untwisted algebra gives the same free exterior basis with an invertible \(\chi\)-factor on odd words. After an active matrix corner, this is free over \(\Lambda_{16}\); reattaching the active matrix factor gives projectivity. This statement does not constrain the gauge image before using exactness.

Use the [bound ordinary component comparison](p05_full32_pure_spinor_full_first_normal_transport-20261203.md), under its polynomial resolution completeness premise. In degrees \(0,1,2\), the ordinary flat component complex is exact at nonzero \(k\): contraction with any \(u\) such that \(k(u)=1\) resolves the form gauge-for-gauge arrows, and the linear metric and spinor gauges are injective. The polynomial chain equivalence carries that exactness to \(A\), so \(H^0=H^1=H^2=0\) for the actual minimal differential. This uses all parameter stages, not the computed physical kernel dimension. Shift parity by the ghost index when viewing the odd differential as a module map. The resulting sequence of charge modules is exact:
\[
 0\longrightarrow A^0\xrightarrow{Q_k} A^1
   \xrightarrow{Q_k} A^2\xrightarrow{Q_k} A^3
   \longrightarrow W_{\min}\longrightarrow0 .
\]
The embedded \(A^0\) splits because it is projective-injective. Then \(A^1/\operatorname{im}Q_k|_{A^0}\) is projective-injective and its embedding in \(A^2\) splits. The same argument splits the actual gauge image in \(A^3\) and makes \(W_{\min}\) projective. The argument would fail if there were a lower-ghost cohomology at the specified fibre. No analogous claim at \(k=0\), or for the Cartan-restricted ring, is used.

## A common, finite polynomial section of the gauge projection

Projectivity lifts the identity map of \(W_{\min}\) through the surjection \(\pi_W\) as an even \(\mathscr C\) map. One can instead lift it through \(B^3\to W_{\min}\) and then pass to \(W_{\rm nm}\). The following gives an explicit construction in terms of free-module generators and uses no choices of a parameter homotopy for individual charges:

1. Choose an even rank-one active idempotent \(e\), with compatible active matrix units. The corner \(eW_{\min}\) is a finite projective, hence graded free, module over \(\Lambda_{16}\). Choose a homogeneous vector-space basis modulo the radical augmentation ideal and lift it to free generators \(u_j\) in \(eW_{\min}\). The free basis assertion follows from graded Nakayama and projectivity over the local exterior algebra.
2. For each \(u_j\) choose any genuine minimal polynomial representative \(x_j\). In \(B^3\) use \(e(\widehat S)\iota x_j\) as its lift. This is an actual pole-free polynomial and projects to the correct minimal class.
3. Extend on the free corner basis by \(T_{i_1}\cdots T_{i_d}u_j\mapsto\widehat T_{i_1}\cdots\widehat T_{i_d}\,e(\widehat S)\iota x_j\), with \(\widehat T_i=\widehat\chi\,\widehat S_{{\rm rad},i}\). Extend to the full module by the corresponding corrected active matrix units. With the same order and parities, this is a map for **one** algebra, not a separate choice for each charge. The words have at most 16 radical letters and the active matrix units are finite polynomials in the corrected active charges. Every lift is therefore finite and polynomial in the admitted variables.

After passage to the actual quotient this is the desired simultaneous section. Projecting its chosen cochain lifts returns representatives of the original classes, not necessarily the original raw cochains. Equivariance holds exactly on the quotient; this construction does not require commutation with multiplication by \(\lambda\) or compatibility with \(Q\) at other ghost degrees. In particular the strict holomorphic-coordinate-linear chain obstruction and this positive splitting concern different questions. Count truncation and multiplication by a bosonic Gaussian were not used.

The positive-count kernel remains a proper nonzero invariant submodule; at this fixed momentum it has a complementary charge submodule, so the unrestricted field quotient is not irreducible. No claim is made about a simultaneous Lorentz-equivariant splitting, locality in momentum, a section regular across the normal trait, or a splitting chosen to preserve a specified cohomological embedding on the physical waves. The established contraction, wave count, regulated gauge identity and separation do not change.

[Literal defect and premise bindings](p05_full32_nonminimal_null_gauge_section-20261203.json) |
[Small checker](../../../scripts/offshell11/p05_full32_nonminimal_null_gauge_section.py).
