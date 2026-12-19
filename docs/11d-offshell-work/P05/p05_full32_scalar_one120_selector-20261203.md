# Real nonnull selection of one scalar 120 and the conjugate spinor pair

**The nonnull selector exists.** The positive three-form copy is the real \(+1\) eigenspace of the pinned exchange \(X\) on the full right \(120\) isotype, not either complex exterior degree by itself. Combined with the real conjugate \(16\) pair it gives the \(120_+\oplus(16_+\oplus16_-)_{-}\) inventory. Its scalar raw projector has an exact pole of order eight in \(\delta=-p^2\) on the pinned null trait. The pole is an obstruction to this projector extending on the raw lattice, not to existence of a nonnull selector or a saturated image.

## Normalized reference and formal opposite transport

Let \(C_{\rm right}\) be the compact Casimir after subtracting the left charge spin action. Its spectral projectors are \(P_\lambda=\prod_{\mu\ne\lambda}(C_{\rm right}-\mu)/(\lambda-\mu)\) on the nine calibrated eigenvalues. On the scalar \(P_{21}\) selects exactly two copies of \(120\) in exterior degrees \(2,14\), and \(P_{45/4}\) selects exactly the two conjugate \(16\)'s. There is no third type at either eigenvalue. Use the reference projector
\[
 P_0=P_{21}\frac{I+X}{2}+P_{45/4}.
\]
Here \(X\) on the first isotype is the exchange in the degree-2/14 frame normalized by the literal three-gamma intertwiner and its Majorana partner. It is not an abstract choice of coordinates. Reality is \(X\) followed by conjugation, so \((I+X)/2\) is real. In the real fixed frame its matrix is \(\operatorname{diag}(1,0)\). The reflection normalizer on this block is \(X\otimes\tau_{120}\), obtained from the actual signed Clifford complement, so it commutes with \(P_0\). The entire odd conjugate spinor pair is also preserved by reality and this normalizer.

For example, assign the normalized rest form \(G=+I\) on the selected \(120\) line and \(-I\) on the complete real \(16\) pair. It preserves the selector; on the two-copy \(120\) it is the positive restriction of the split exchange form. Write the opposite kinetic at the reference point as \(E G\), where \(E\) is the PBW reversion from the [paired endpoint test](p05_full32_scalar_opposite_ward-20261203.md). The actual opposite spin transport is \(g\) with \(E g=\mathcal T\) times the parity phase, and \(P_0\) commutes with \(\mathcal T\) and parity. Thus the opposite selector is \(gP_0g^{-1}=E P_0 E\) in the normalized PBW charts. Since the reference projector is self-adjoint and commutes with \(G\), it obeys
\[
 (E P_0 E)^T (E G)=(E G)P_0 .
\]
The selector is compatible with the **same** opposite Ward pairing. A match to the old physical kinetic has not been tested here.

## Explicit rational covariant descent

For nonnull \(p\), choose over an algebraic extension a fourth root \(\rho\) of \(\delta=-p^2\), and a spin frame \(L\) taking \(e_0\) to \(p/\rho^2\). On scalar raw monomials let \(D_\rho\) multiply theta degree \(k\) by \(\rho^k\); this implements the uniform momentum scale \(\rho^2\). With the actual raw scalar spin action \(L_*\), define
\[
 P(p)=L_*D_\rho P_0D_\rho^{-1}L_*^{-1}.
\]
Frame changes at fixed \(\rho\) lie in the complexified compact stabilizer, which commutes with \(P_0\). The change \(\rho\mapsto-\rho\) is scalar parity. The change \(\rho\mapsto i\rho\) reverses the normalized timelike vector, so the spin frame must also change by the continued opposite lift. In raw scalar degree \(k\) that lift is \((-i)^k\Lambda^k T\), up to the central parity sign; it cancels \(i^k\) from the fourth-root change, leaving \(\mathcal T=\Lambda T\), which commutes with \(P_0\). This checks both possible spin-lift signs. All algebraic choices cancel, and Majorana conjugation preserves the formula. Thus \(P(p)\) is real and rational with no square-root choice. On the nonnull locus it is the descent of a regular formula on the fourth-root and spin-frame cover; the denominators in local frame coordinates are not additional invariant obstructions.

The rank of its multiplicity space is \(120+32=152\), hence the selected strict nonnull carrier has \(4{,}980{,}736\) directions per parity. This is an inventory and projector result, not an ordinary arrow or stationary-action construction.

## Exact raw null pole

On \(p(s)=k+s^4\ell\) the spin and scale transport has theta weights \(0,2\) on active and radical coordinates. Use the positively oriented adapted orthonormal frame of the [trait test](p05_full32_scalar_normal_pair-20261203.md). At unit rest the raw scalar PBW algebra is the matrix algebra on the \(65{,}536\)-dimensional oscillator; extraction of its empty word is the normalized matrix trace. Let \(S_f\) be the pure radical volume of the sixteen \(f_j\). On the selected right \(120\), \(S_f=X\tau_{120}\) so it acts as the natural reflection with trace \(84-36=48\). On the added conjugate \(16\) pair it exchanges the two inequivalent chiral spaces and has trace zero. Therefore the coefficient from pure radical volume to the empty output in the **rest** raw projector is exactly
\[
 [1]\;P_0(S_f)=48/65536=3/4096 .
\]
For the other real \(120\) selector the sign is reversed. Transport multiplies that entry by \(s^{-32}\), since its output has radical degree zero and its input has degree sixteen. No entry can have worse order in this chart, so the pole is exact: \((3/4096)\delta^{-8}\) for the chosen sign. This is a pole on actual fixed raw coordinates, not a moving-frame singularity.

This rules out using the same formula as a regular projector across the null cone. It does **not** rule out the saturated image lattice of this changed inventory. The next necessary computation is that image lattice and its actual paired null restrictions; the old two-\(120\) nullity floors cannot be copied to the new lattice.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_one120_selector.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_one120_selector-20261203.json

Receipt SHA-256: 6e69a90962659a9dc6d51213fe55cae1bb86ebb1ea9f42da6460a420f1c67c88.
