# First Q-descendant gate for the restricted four-form curvature map

Let $R=k[p]/(p^2)$, $W_G=\Lambda^4V$ (dimension 330), $W_F=\ker(\Gamma\cdot:\Lambda^2V\otimes S\to V\otimes S)$ (dimension 1408), and $G_4=\operatorname{im}P_G$ with $P_G=\epsilon\iota$. The corrected grade-24 source line $T:W_G\to C_\sigma$ restricts to a nonzero map $T|_{G_4}$. The current evidence retains the physical 84 at nonzero null momentum but does not yet place its entire image in the superspin selector kernel.

The old first parameter supercharge block is $\Psi=\Phi/30:S\otimes W_G\to W_F$. The sealed six-term exterior map $E$ satisfies $\Phi E=-315\Pi_2$, and $\Pi_2$ is the identity on $W_F$. Hence the exact right inverse is

$$t_F=-2E/21,\qquad \Psi t_F=1_{W_F}.$$

The projector $R_\Phi=1_{S\otimes W_G}-t_F\Psi$ has image $\ker\Psi$ and rank $32\cdot330-1408=9152$. The factor of two in $t_F$ is essential: $-E/21$ is the right inverse for $\Phi/15$, not for the physical block $\Phi/30$.

Define the source/image first-descendant operation on a decomposable spinor-four-form tensor by

$$H(e_\alpha\otimes A)=\widehat F\,Q_\alpha\,T(P_GA)\quad\text{in }I_\sigma/sI_\sigma.$$

Right supercharges preserve the constrained image, so this is typed on the intrinsic null fiber. There exists a linear map $S_F:W_F\to I_\sigma/sI_\sigma$ satisfying $S_F\Psi=H$ **if and only if**

$$H R_\Phi=0.$$

If this identity holds, $S_F=H t_F$ is the unique forced candidate. A nonzero intrinsic image class for **one** $R_\Phi(e_\alpha\otimes A)$ disproves Q-equivariance of this specific restricted curvature seed with the saved old first-descendant law. A zero on one vector proves nothing beyond that vector. Full positive certification requires a complete spanning test of the 9152-dimensional kernel, reduced by Lorentz irreducibles or a complete exact row basis.

An eight-term exact kernel canary is now available in the saved `GRAVPOL1` physical basis: [sparse $\ker\Phi$ receipt](actual-image-curvature-fourform-grade24-kerphi-sparse-canary.json), SHA-256 `0a92c016a439ec1e5d3c7d235c4dd80b7a2ab21d1e756c9ea6e6b623b836d1fc`. Its $\Phi$ image is zero on all 1,760 output cells, deleting one term gives a nonzero mutation, and its old $P_G$ image has eight nonzero spinor-four-form cells at $p^a=(1,1,0,\ldots)$. An [independent replay](actual-image-curvature-fourform-grade24-kerphi-independent-audit.json), SHA-256 `35d19b94c78f186bf019534e6e0f860d04008d4a58ee37fb0c23e72a0086ac22`, confirms both counts. This establishes a nonvacuous input but has **not** evaluated $H\kappa$ in the intrinsic image. Since $H\kappa$ is odd, the saved even scalar beta row cannot be applied directly; the next implementation needs a certified odd-$16$ Morita row or a rigorously typed two-charge evenization whose nonzero scalar value implies $H\kappa\ne0$. A zero scalar projection would not be a positive test.

The next bounded operation is to apply the homogeneous $T\circ P_G$ source to the eight-term $\kappa$, act with the corresponding right charges, and reduce $\widehat F H\kappa$ in the intrinsic null-image lattice. It must check a typed odd target row or a certified active-charge evenization, with a mutation and an $s$-adic cancellation bound. The pointwise $p^2=0$ symbol is not an acceptable substitute. A nonzero class closes this specific first-descendant law negatively; a zero class remains only one screened kernel vector.

## Conditional fixed-fiber shortcut

At a fixed nonzero null momentum, the old physical curvature fiber $P_p$ and the selected fiber $S_p$ are both $256$-dimensional irreducible graded modules for the same pinned active $\mathrm{Cl}_{16}\cong\mathrm{Mat}_{256}(k)$. There is a charge-intertwining isomorphism between them, unique up to scalar. Their compatible $\mathrm{Spin}(9)$ actions differ, after this identification, by a one-dimensional character; connected semisimple $\mathrm{Spin}(9)$ has no nontrivial such character. Fix parity by matching the even 84. The old $G_{4,p}$ is one irreducible even 84, and $S_p$ contains one even 84. Therefore, **if the entire $T(G_{4,p})$ lies in $S_p$**, its nonzero $\mathrm{Spin}(9)$ map is a scalar multiple of the restriction of that charge-intertwining isomorphism. Any nonzero 84 vector is cyclic for the active Clifford algebra, so the identification extends to the full physical fiber. In particular $H\kappa=0$ for every $\kappa\in\ker\Psi$ at this fixed fiber, using the saved old identity $L_F\Psi=Q_{\rm curv}L_G$.

This makes the selector test the first decisive gate: a certified selector pass on one highest vector, together with equivariance and the already proved nonzero 84 response, selects the whole 84 at that fixed fiber. Lorentz covariance then transports the pointwise conclusion over the nonzero null orbit. It does not by itself supply an affine-origin extension, a regular polynomial lift of every 1408/1144 parameter, or preservation of their full gauge-relation module. The direct $H\kappa$ test remains an independent bounded obstruction if the selector gate does not pass.

Even if $H R_\Phi=0$, this does not by itself prove descent through the full old $K_F$ relations or the Weyl-sector relations, nor supersymmetry closure and selector membership. Those are separate gates. The finite test is conditional on first confirming the full $T|_{G_4}$ image lies in the physical selector, since a Q-compatible map into an unselected larger image is not yet a physical supergravity bridge.

Inputs: [first polynomial gravitino descendant](../../adynkra-11d-polynomial-gravitino-descendant-20260912.md), [physical parameter supersymmetry](../../adynkra-11d-physical-parameter-supersymmetry-20260912.md), [free-gauge transfer normalization](../../constrained-construction-radical-pair-free-gauge-transfer-20260913.md), and [restricted four-form curvature gate](actual-image-curvature-fourform-grade24-restricted-curvature-gate.json).
