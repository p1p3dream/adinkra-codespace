# Full 32-charge exterior dilation and its null-spectrum obstruction

29 November 2026.

A changed finite Lorentz field and gauge presentation gives strict polynomial supersymmetry at all eleven momenta, with exactly the old kinetic block and both old transformation blocks in a polynomial orthogonal split. It does **not** give physical off-shell supergravity. With the tensor kinetic it has \(2^{39}\) null Euler modes per parity instead of 128. More generally, on the same regular exterior gauge quotient, **every** even invariant kinetic has either zero null Euler modes or at least **1,647,360 per parity**. A different invariant kinetic alone cannot repair the spectrum.

## Global action and old-block compression

Write \(H=B\oplus F\) for the authenticated \(231\mid352\) old raw fields, \(q_x\) for the old charge-linear arrows, \(G_H\) for the actual old gauge, and \(K_H\) for the normalized old kinetic. The old arrows preserve \(G_H\) and satisfy the action adjoint identity; they need not close. Let \(C_{\rm ch}\) be the real 32-dimensional charge space and \(\kappa_p=C\Gamma\cdot p\) the archived symmetric half-translation matrix in its charge basis. Use the finite real Lorentz representation \(\mathcal S=\Lambda^\bullet C_{\rm ch}^\vee\), with parity exterior degree modulo two. Set
\[
 \delta_x(p)=\iota_x+\varepsilon(\kappa_p(x,-)).
\]
Contraction and wedge give \(\{\delta_x,\delta_y\}=2\kappa_p(x,y)\) as an identity over the full momentum polynomial ring. The top Berezin pairing \(\langle u,v\rangle=\int uv\) is constant, nondegenerate, and Spin-invariant. In the connected spin representation the top charge volume \(\omega\) is invariant; normalize \(\int\omega=1\). The contraction derivation identity and odd wedge sign give
\[
 \int (\delta_x(-p)u)v+(-1)^{|u|}\int u\,\delta_x(p)v=0.
\]
Extend this pairing to \(\mathcal S\otimes H\) by the even tensor kinetic
\[
 K_\otimes(u\otimes h,v\otimes k)
   =(-1)^{|h||v|}(\int uv)\,K_H(h,k).
\]
The same formal adjoint identity holds with total parity. All fields and \(I\otimes G_H\), including the inherited gauge-for-gauge arrows, are Lorentz covariant. Use the even map
\[
 T=1+\sum_a\varepsilon(\theta^a)\widehat\otimes q_a(p),
 \qquad Q'_x=T^{-1}(\delta_x\otimes1)T,\qquad
 K'=T^\dagger K_\otimes T.
\]
Here the hat uses the graded tensor sign, and formal adjoint on an even transformation includes \(p\mapsto-p\). The sum \(T-1\) raises exterior degree, so its 33rd power is zero and \(T^{-1}=\sum_{j=0}^{32}(1-T)^j\). The paired charge/dual-charge sum is covariant; \(T\) and \(T^{-1}\) preserve the actual tensor gauge image because every \(q_a\) preserves the old one. The exterior action preserves that image and commutes with its inherited reducibility maps. In the transformed presentation the parameter-to-field gauge map is \(T^{-1}(I\otimes G_H)\). There is no inverse momentum or kinetic operator.

Define \(i(h)=(1+\omega/2)\otimes h\). For \(v'=Tv\), define
\[
 P v=\int v'_{32}+\tfrac12 v'_0+
         \sum_a q_a(p)\!\int\theta^a\wedge v'_{31}.
\]
On homogeneous \(h\), \(Ti(h)=h+\omega h/2+\sum_a\theta^a q_a h\). The degrees 0 and 32 yield \(Pi=1\). In \(i^\dagger K'v\), the degree-one term in \(Ti(h)\) pairs with degree 31 and has sign \((-1)^{|h|+1}\). The old identity
\[
 K_H(q_a(-p)h,k)=-(-1)^{|h|}K_H(h,q_a(p)k)
\]
cancels that sign. This gives the exact polynomial identity \(i^\dagger K'=K_HP\), and hence \(i^\dagger K'i=K_H\). In \(P Q'_x i\), the contraction of the degree-one term contributes \(q_x/2\) via the degree-zero slot. The contraction of \(\omega/2\) contributes \(q_x/2\) via the degree-31 slot, using \(\theta^a\wedge\iota_x\omega=x^a\omega\). No wedge term reaches a slot read by \(P\). Thus \(P Q'_x i=q_x\), with both old parities retained literally.

The split \(\operatorname{im}i\oplus\ker P\) is polynomial and kinetic-orthogonal. To use fixed real Lorentz raw modules, restrict \(1-iP\) to the constant complementary module \(\ker \pi_0\), with inverse \(1-i\pi_0\) on \(\ker P\), where \(\pi_0\) is degree-zero extraction before \(T\). The formulas \(PG'\subseteq\operatorname{im}G_H\) and \(i(\operatorname{im}G_H)\subseteq\operatorname{im}G'\) follow from old gauge preservation and \(G'=T^{-1}\operatorname{im}(I\otimes G_H)\). This splits the actual gauge image as well, rather than identifying leftover Euler modes as gauge by definition.

## Exact failure of the tensor kinetic

At \(p=e_0+e_1\), the literal normalized old even and odd kinetic ranks are 47 and 192. The ordinary actual gauge ranks are 56 and 32 at each nonzero momentum: the symmetric gradient has rank 11, the exterior three-form gauge has rank 45, and the fermion gradient has rank 32. The null Euler quotient has \(231-47-56=128\) even and \(352-192-32=128\) odd directions, as also follows on the punctured null cone by covariance and formal parity. The invertible exterior top pairing and the actual tensor gauge give
\[
 \ker K'/\operatorname{im}G'
 \cong \mathcal S\otimes(\ker K_H/\operatorname{im}G_H)
\]
at each momentum. At each nonzero null momentum the result is \(2^{31}(128+128)=2^{39}\) in **each** parity. An invertible change of field coordinates cannot alter it.

Over the polynomial momentum ring the [old Noether kernel equals the actual old gauge image](physical-fk-constant-radical-witt-corollary-20261129.md). Tensoring with a finite free factor preserves this equality, and \(T\) is polynomially invertible. The excess null Euler solutions are therefore not missing polynomial Noether generators for the original tensor kinetic.

## Stronger obstruction: arbitrary invariant kinetic with the same gauge quotient

This is a fibre argument at \(p=e_0+e_1\); a proposed physical theory must pass at that point. Undo \(T\) and keep the exterior action and \(I\otimes G_H\), but allow an **arbitrary** even kinetic invariant under all 32 charges and descending against that gauge on both sides. It need not factor, preserve the old pullback, or be bounded in derivative order. Work over \(\mathbb C\) to count ranks of the real system without signature restrictions.

The exact rank of \(\kappa_p\) is 16. Split charges into a nondegenerate active space \(A\) of dimension 16 and the radical \(N\) of dimension 16. At this fibre the action on the exterior factor is a Clifford action on \(\Lambda A^\vee\) and pure contractions on \(\Lambda N^\vee\). The true source is \(V/\operatorname{im}G(p)\) and the dual target is \(\operatorname{Ann}(\operatorname{im}G(-p))\), with \(V=\mathcal S\otimes H\) and \(G=I\otimes G_H\). Identify the latter with \(\mathcal S\otimes(H/\operatorname{im}G_H(-p))^\vee\) by the top pairing tensored with graded evaluation on the old factor. Denote this pairing by \(\mathcal B\). Write the descended kinetic as \(\mathcal B(u,Lv)\). Its Ward identity is \(\mathcal B(\delta_x(-p)u,Lv)+(-1)^{|u|}\mathcal B(u,L\delta_x(p)v)=0\). Applying the formal adjoint identity of \(\mathcal B\) to the first term gives \((-1)^{|u|}\mathcal B(u,(L\delta_x(p)-\delta_x(p)L)v)=0\), so \(L\) intertwines by nondegeneracy. The dual here applies only to the old factor; the identified exterior action on the target is \(\delta_x(p)\).

The ungraded active Clifford algebra is \(\operatorname{Mat}_{256}(\mathbb C)\). For instance eight creation/annihilation pairs act on an eight-generator exterior algebra and generate its matrix units. The normalized active volume element \(\Gamma_*\) squares to one, anticommutes with active charges and commutes with radical charges. Therefore the \(u_n=\Gamma_*\delta_n\) commute with the active matrix algebra and generate a separate exterior algebra \(E_N\) on 16 generators.

Both source and target are free over \(E_N\). To see this, reorder the old graded factor before \(\Lambda N^\vee\) and call the combined active and old factor \(U\). The \(u_n\) act as \(W\otimes\iota_n\), with \(W=\Gamma_* (-1)^{|U|}\) an involution on \(U\). The change \(W^d\) on radical exterior degree \(d\) untwists the action to pure contractions. Those contractions are a regular left module: their products on a top form give a basis. An active matrix corner reduces source and target to direct summands of free \(E_N\)-modules, hence projective. They are free because \(E_N\) is finite local: lift a basis modulo its nilpotent augmentation ideal to a split surjection from a free module, and the complementary kernel vanishes modulo the ideal and then vanishes by nilpotence. Their ranks are both \(2^{16}\cdot495/256=126{,}720\) since the ordinary old gauges have equal ranks at \(p\) and \(-p\). No graded freeness assertion is needed here.

It follows that the active matrix factor extracts a square intertwiner on equal-rank free \(E_N\) modules. Use unit pivots to eliminate rows and columns until the residual block has all entries in the augmentation ideal \(J\). This works over the exterior algebra with the order of matrix factors respected, since every element outside \(J\) is a unit. A nonzero kernel requires a residual block of size \(r\ge1\). Its restriction sends \(J^8 E_N^r\) into \(J^9 E_N^r\). Consequently the kernel on the active multiplicity space has dimension at least
\[
 \dim J^8 E_N^r-\dim J^9 E_N^r=r\binom{16}{8}=12{,}870r.
\]
Restoring the 256-dimensional active matrix factor gives total null Euler dimension at least \(256\cdot12{,}870r\). An invertible odd active charge pairs the two parities of this kernel, so each parity has at least \(128\cdot12{,}870r \ge 1{,}647{,}360\) modes whenever any modes survive. This counts Euler solutions after the actual gauge quotient.

In particular, adding covariant-derivative terms built from \(\iota_x-\varepsilon(\kappa_p(x,-))\) to the kinetic cannot give \(128\mid128\) on this fixed exterior gauge quotient. A viable exterior presentation must change the actual gauge/constraint quotient so that the rank-16 radical no longer has the free-module multiplicities used here. The obstruction does not cover arbitrary new gauge submodules, constrained superfields, or arbitrary off-shell presentations.

## First changed-quotient test: polynomial slash-selected radical

Exactly \(128\mid128\) modes would give **one** active simple, or a one-dimensional kernel on the active multiplicity space. The nilpotent augmentation ideal must act trivially on that kernel. Thus every radical charge must send each physical Euler solution into actual gauge.

Consider the polynomial choice \(D_{\slashed p\zeta}\), with \(D_x=\iota_x-\varepsilon(\kappa_p(x,-))\) and \(\slashed p=\Gamma\cdot p\). Its parameter \(\zeta\) is an arbitrary charge spinor. This is Lorentz equivariant and \(\{\delta_x,D_y\}=0\), so both the common constraint kernel and the gauge image generated with unrestricted field-valued parameters are \(Q\)-stable. The gauge parameters for each odd \(D_y\) have the opposite parity from their images. At nonzero null \(p\), the image of \(\slashed p\) equals \(\ker\kappa_p=N\), since slash squares to zero and has rank 16. Then \(D_{\slashed p\zeta}\) is pure radical contraction. Its common kernel is the radical degree-zero subspace, and the sum of the images is the span of every radical degree below 16. The gauge quotient therefore retains exactly the top radical degree. Either presentation removes the radical factor at null and leaves \(2^{16}\) exterior directions before tensoring with the old quotient.

It fails off shell. At every nonnull real \(p\), \(\slashed p\) is invertible and \(\kappa_p\) is nondegenerate. Some \(x=\slashed p\zeta\) obeys \(\kappa_p(x,x)\ne0\), and \(D_x^2=-\kappa_p(x,x)I\) makes \(D_x\) invertible. The common constraint kills the entire exterior sector, and the proposed unrestricted gauge image likewise fills it. Neither presentation preserves the ordinary nonnull old field quotient, which has \(175\mid320\) directions before equations. In the gauge version any polynomial kinetic annihilating these shifts must vanish identically on this sector, since the shifts already span it on a dense set. Thus the literal radical selector cannot be extended by this unrestricted prescription. This does not exclude linked parameters, mixed gauge maps, or an enlarged constrained complex whose nonnull quotient remains nonzero.

The [linked slash-gauge graph](physical-fk-full32-slash-graph-20261129.md) retains the full nonnull exterior quotient but still has at least \(2^{39}\) null Euler directions per parity with its factorized kinetic, even allowing all polynomial Noether gauges for that kinetic.

## Exact replay and scope

The [receipt](../results/component_euler_action_signature_20261129/full32-exterior-tensor-dilation-exact.json) binds the literal gamma and component archives, reconstructs 31,223,808 old transformation cells and 1,362,944 Rarita kinetic cells, and recomputes the two null kinetic ranks and null charge rank over the rationals. The authenticated old action certificate is bound, not rerun. A compact four-generator control tests the action signs, inverse, projection, and closure on 13 exact integer parameter values for polynomial degree at most 12. Omitting one projection half fails two control cells. The full-dimensional identities and arbitrary-kinetic obstruction are algebraic proofs, not extrapolations from the control. No product-sized matrix is allocated.

The frozen physical \(F/K\) findings, the W65 line witness, and its fixed-inventory Lorentz obstruction are independent and unchanged. This computation supplies neither the missing physical off-shell formulation nor an irreducibility theorem.
