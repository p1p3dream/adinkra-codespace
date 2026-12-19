# Infinite Hilbert shift tower: strict charges, but the null modes still come in pairs

29 November 2026.

A concrete infinite auxiliary tower was tested without a component census. Its square-summable completion carries all 32 strict charges on the two normalized opposite momentum curves and an invariant continuous kinetic. The nonshell kinetic is invertible. At null it has **two** active simples, \(256\mid256\), with genuine transverse crossing, not the required one. Removing the extra half with a unilateral shift leaves an unwanted null direction off shell. Gauging the difference operator \(I-S\) gives a dense, nonclosed actual image and forces every continuous kinetic on that tower to vanish. This is a scoped test of a Hilbert shift architecture, not an obstruction to all infinite towers.

## The specified field spaces and completion

Work on the two complexified normal charts
\[
 p_\pm(s)=\pm((1+s)e_0+e_1)
\]
near nonzero null momentum. This is a local normal construction, not an eleven-momentum Lorentz lift or a real old-action embedding. The archived charge split has active block \(\pm(2+s)I_{16}\) and radical block \(\pm s I_{16}\).

Use a graded active simple \(S_{\rm a}\) of dimension \(128\mid128\), given by eight creation/annihilation pairs. On the plus chart, the active generators are \(\sqrt{2+s}\) times the standard Clifford generators; the square root is regular on a small normal neighborhood. On the minus chart take \(Q_{\rm a,-}=-Q_{\rm a,+}^{\mathsf T}\mathsf P_{\rm a}\). They obey the negative charge bracket and the active Ward identity with the usual parity sign. Use a regular exterior module in the sixteen normal charge directions with \(\delta_\pm=\iota\pm s\varepsilon\). Their graded tensor product is \(V_\pm\). In \(V_\pm\), weight only the top radical degree by \(s\) to define a finite free lattice \(L_\pm\) with inclusion \(J_\pm:L_\pm\to V_\pm\). The induced normal charge maps are regular: contraction out of the weighted top has a factor \(s\), and the wedge into it loses its factor \(s\) in the lattice coordinates. The inclusion intertwines strictly. The paired active form and radical top pairing give a perfect continuous finite-dimensional bilinear Ward pairing \(B\) between \(V_-\) and \(V_+\), with the formal reverse sign dictated by total parity.

Choose the two countable field spaces
\[
 X_\pm=L_\pm\oplus\ell^2(\mathbb N,V_\pm),\qquad
 Y_\pm=\ell^2(\mathbb N,V_\pm).
\]
The coefficient sequences are square summable in a fixed norm on each finite Clifford factor. The action uses the **continuous complex-linear dual**, identified through the componentwise bilinear pairing between opposite charts and an \(\ell^2\) sum. This is not the space of unrestricted sequences or its algebraic dual. The proposed gauge is zero; its actual image and closure are both zero. All 32 charges act componentwise, with bounded norm on each fixed small normal interval, so closure holds on **all** admissible sequences, not only finite-support sequences or solutions of the kinetic.

## Concrete shift and its exact null pair

Let \(S\) be the unilateral right shift on \(Y\), and let \(E_0\) include the zeroth slot. The field map in the off-diagonal kinetic is
\[
 F_\pm(s)(x,w)=E_0 J_\pm(s)x+S w
              =(J_\pm(s)x,w_0,w_1,\ldots).
\]
It is bounded, regular in \(s\), and intertwines the componentwise charges. Use the even bilinear action
\[
 K_+(s)=
 \begin{pmatrix}0&F_-^{\mathsf T} B\\ BF_+&0\end{pmatrix}
\]
with the opposite formal parity adjoint for \(K_-\). The sum converges by Cauchy-Schwarz. The Ward identity follows from that of \(B\) and the two intertwiners. For \(s\ne0\), inversion is exact: recover the head by \(J^{-1}\) on the zeroth slot and the tail by deleting that slot. This is a bounded inverse at fixed nonnull momentum; its simple pole as \(s\to0\) is a kinetic calculation, not an inverse in the charges or the gauge. In particular on the timelike ray it is an actual strict Clifford representation with an invariant pairing on both parities, not an inventory count. The supersymmetry action remains regular at the null point even though this inverse does not.

At \(s=0\), \(F\) has one active simple in its kernel, the weighted radical-top head, and one in its cokernel, the unsupplied regular radical-top zeroth slot. In the full action, top pairing identifies the cokernel dual with the radical-degree-zero part of the opposite \(Y\) slot. All radical charges kill both kinetic kernel pieces. The derivative \(\dot J\) maps the weighted top into the missing top with coefficient one. Thus the two null pieces pair with a nondegenerate crossing form, giving \(256\mid256\) ordinary-direction poles. The tail contributes no Euler modes and no infinite-level boundary states. This construction does **not** give the old \(128\mid128\) system or preserve an authenticated old action that was not embedded.

The finite proof cannot simply assign finite \(m\) to an arbitrary Hilbert directional complex: its terms are no longer finite vector bundles and its cohomology need not have finite generic ranks or the algebraic duality used in the proof. But this candidate does not exploit that possible failure. For the regular exterior tails the directional contracting homotopy is the same bounded finite matrix on every copy, on a chart where one coordinate is nonzero. The tail is exact even after completion. On the kinetic side the tail shift after removing the head is an isometric reindexing onto the tail with bounded inverse. The whole rank change is finite and in the head.

## Why the obvious shift and gauge replacements fail

**Bare unilateral shift.** Dropping the head turns \(F\) into \(S\). Its kernel is zero and its closed range misses the entire zeroth \(V\) slot, at every \(s\), not just null momentum. Its formal dual therefore creates unwanted nonshell zero modes. Truncating to finitely many slots and dropping the outgoing boundary produces a spurious last-slot kernel that is absent in the square-summable model. That truncation is not a proxy for actual Euler modes.

More generally, in a norm-continuous Hilbert off-diagonal family with a Fredholm \(F(0)\), invertibility on the punctured interval forces index zero at \(s=0\). The Fredholm index is locally constant. Consequently kernel and cokernel dimensions are equal. In a formally paired family with the same \(F\) dimensions at the two momentum signs, the full action doubles those dimensions. If the kernel and cokernel are reduced active simples, their total number is even. This argument requires a bounded nonshell inverse and a Fredholm limit, not just a zero kernel off shell. A non-Fredholm, unbounded-domain, or genuinely non-off-diagonal tower is not excluded by it.

**Difference gauge \(I-S\).** A natural alternative is to take the actual gauge image \(\operatorname{im}(I-S)\) on the regular \(\ell^2\) tail. The map is bounded and commutes with all charges. Its range is dense, since the adjoint kernel consists of square-summable constant sequences and is zero. It is not closed: normalized initial constant blocks have difference norm \(\sqrt{2/N}\) and the operator is injective, so it cannot have a bounded inverse onto a closed range. The actual image is not the entire space; for example the zeroth unit sequence is not in it, because inverting the difference gives a constant sequence. Hence the actual quotient is non-Hausdorff, whereas the quotient by the **closure** is zero.

A continuous kinetic that annihilates the actual image already annihilates its closure, so it vanishes on this entire tail either way. Declaring the closure gauge removes any leftover algebraic class, but cannot leave an old wave residue. Keeping the non-Hausdorff class does not fix the action. This rejects the proposed difference gauge without conflating actual images with their closure.

## Gate for a different tower

This test rejects merely repeating contractible regular blocks, replacing their pairing by a Fredholm off-diagonal shift of odd index, or treating a dense gauge image as a source of physical poles. It does not establish a positive infinite 11D construction. The next nontrivial candidate would need a specified continuous action with a genuinely coupled tail, an actual completed gauge image, and an isolated \(128\mid128\) crossing of the old Euler modes without a leftover nonshell slot. Closure on arbitrary admissible sequences must still be checked before imposing those equations.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-hilbert-shift-tower-gate-exact.json) checks the normal head signs and two nondegenerate crossing directions in a compact four-radical control, the artificial terminal kernel of a finite shift, and the exact difference-gauge squared norms. The infinite index, boundedness and density results are the direct Hilbert arguments above.
