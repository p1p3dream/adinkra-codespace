# A strict paired action can hide a second propagating simple from the old-type probes

29 November 2026.

There is an explicit shared 32-charge normal-chart control with a regular action and a regular supersymmetry-intertwining readout. Its observable Green function has exactly **one** reduced active simple in its pole residue, \(128\mid128\), but the actual action propagates **two**, \(256\mid256\). The simple that the readout misses has a nonzero wave crossing form and is not gauge. The compressed response has zeros that make its inverse singular, precisely the failure allowed by the [observable-complement gate](physical-fk-full32-observable-compression-inverse-gate-20261129.md). This is a local diagnostic, not a full off-shell 11D realization or an embedding of the authenticated old action.

## The shared strict paired action

Use the normalized opposite curves \(p_\pm(s)=\pm((1+s)e_0+e_1)\). The active charge form is \(\pm(2+s)I_{16}\), the radical charge form \(\pm sI_{16}\). Take one graded active Clifford simple \(S_{\rm a}\), of dimension \(128\mid128\), with its ordinary perfect Ward pairing between the two charts. For example start with the creation/annihilation model at the plus chart and use the formal negative-bracket adjoint at the opposite chart as in the [strict tower head](physical-fk-full32-hilbert-shift-tower-gate-20261129.md). Tensor it, in the graded sense, with the exterior module in the 16 normal directions:
\[
 V_\pm=S_{\rm a}\widehat\otimes \Lambda N^\vee,\qquad
 \delta_{i,\pm}=\iota_i\ \pm\ s\varepsilon_i
\]
on the exterior factor. Let \(B\) denote the perfect paired form, using the top exterior pairing with the Koszul sign. It obeys the Ward identities with the stated opposite momentum. All displayed normal maps are regular on a sufficiently small neighborhood; the active \(\sqrt{2+s}\) is a unit there.

Take a second regular lattice \(L_\pm\) by weighting the top radical exterior degree by \(s\), with even intertwining map \(J(s):L_\pm\to V_\pm\). In its basis the charge action is polynomial in the radical factor: contraction from the weighted top carries \(s\), and wedge into the weighted top has its original factor \(s\) absorbed by the basis weight. On \(X_\pm=L_\pm\oplus V_\pm\), take no gauge and use
\[
 K_+(s)=\begin{pmatrix}0&J^{\mathsf T}B\\ B J&0\end{pmatrix}
\]
and the opposite formal adjoint of the appropriate parity. The same even \(J\) is used at both signs in these \(s\) coordinates. This action is the pullback of the regular cross-pairing by \((J,I)\), so it is invariant under the strict charges on **both** parities for all \(s\). It is nonsingular at \(s\ne0\). At \(s=0\) its two null simples are the weighted top of \(L\) and degree zero of the second \(V\); both have zero radical action. The transverse pairing on them is nondegenerate and exchanges the two slots.

## A regular readout with one simple pole

Define the opposite covariant derivatives
\[
 D_{i,\pm}=\iota_i\ \mp\ s\varepsilon_i,\qquad
 D_{\rm vol,\pm}=D_{1,\pm}\cdots D_{16,\pm}.
\]
The individual \(D_i\) supercommute with the charges, so the even volume product intertwines them. In a paired normal chart it also satisfies \(D_{\rm vol,-}^{\mathsf T}B=B D_{\rm vol,+}\): the Ward sign from transposing each odd derivative, together with the reversal of 16 distinct anticommuting factors, gives the positive even sign. The volume sends a radical monomial of degree \(d\) to its complement with coefficient \(\pm s^{16-d}\).

Define the readout \(U_\pm:X_\pm\to V_\pm\) by
\[
 U_\pm(x,y)=T_\pm x+y,\qquad T_\pm=\frac{D_{\rm vol,\pm} J}{s}.
\]
This **is a regular map**; the quotient by \(s\) is exact coefficient division, not a field inverse. For \(d<16\) the volume contributes at least one power of \(s\), and for \(d=16\) the inclusion \(J\) contributes it. Thus \(T_\pm\) and \(U_\pm\) have polynomial radical coefficients. They intertwine the strict charges by the identities for \(D_{\rm vol}\) and \(J\). The readout is onto even at null, since it is the identity on the second slot. This realizes an actual constant-rank charge-invariant observable quotient.

For nonzero \(s\), use the actual inverse of the full paired kinetic and source insertion \(U_-^{\mathsf T}\). Exact block multiplication gives
\[
\begin{aligned}
 {\cal G}_{\rm obs,+}
 &=T_+J^{-1} B^{-1}+B^{-1}J^{-\mathsf T}T_-^{\mathsf T}\\
 &=\frac{2}{s}D_{\rm vol,+}B^{-1}.
\end{aligned}
\]
In dual exterior coordinates the \(B^{-1}\) first sends a covector of radical degree \(d\) into the complementary degree \(16-d\). The volume maps it back with coefficient \(\pm s^d\). The exponents of the observed Green function are therefore exactly \(d-1\): a simple pole on degree zero, a nonzero constant on degree one, and zeros of orders one through fifteen in degrees two through sixteen. The observed residue is one active simple, \(128\mid128\); there are no other observable poles near this normal shell. Its inverse nevertheless has poles of order up to 15. In the complement test of the previous note the regular map \(H_\perp\) has rank only 16 in active-simple units, on a complement of dimension \(2^{16}-1\). The finite **regular** observable kinetic hypothesis is false in this explicit control.

## The invisible state is genuinely propagating

On actual null solutions the first kernel slot is \(L\)'s weighted top and the second is \(V\)'s degree zero. Their images under \(U_\pm\) are the **same** active simple in degree zero: \(T_\pm(0)\) takes the weighted top onto it. Thus the invisible kernel is the difference between these two copies after this identification.

In raw head coordinates it is the graph \(y=-T_\pm(0)x\) inside the full Euler kernel. Its crossing between the two signs is
\[
 -2\,x_-^{\mathsf T}\dot J^{\mathsf T} B D_{\rm vol,+}(0)\dot J x_+.
\]
Indeed on the weighted top \(T_\pm(0)=D_{\rm vol,\pm}(0)\dot J\); the two cross terms then agree by the formal volume identity. The expression is nondegenerate on one active simple: \(\dot J\) selects regular top, \(D_{\rm vol}(0)\) sends it to degree zero, and \(B\) pairs those slots perfectly. It is therefore an additional **propagating** state, not a gauge direction or a zero-action torsion class. Nothing in the observed simple pole detects that loss of physical count.

Thus a strict finite action can pass the narrow old-type response test, even with a regular Q-stable readout and an apparent single observed pole, while still failing the actual Euler-spectrum test. This does not identify the displayed readout with all authenticated old curvatures or solve the infinite observable contract.

The [compact exact control](../results/component_euler_action_signature_20261129/full32-hidden-pole-compression-exact.json) checks both Ward signs and the exact exponents, with four radical generators. It gives crossing rank two for the full kinetic, rank one for the visible residue, and rank one for the invisible crossing. The 16-generator result follows from the signed monomial product and exact block formulas above.
