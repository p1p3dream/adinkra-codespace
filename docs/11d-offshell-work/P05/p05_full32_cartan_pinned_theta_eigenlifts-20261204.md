# Both right-volume signs retain the same pinned ordinary wave

**Result.** In the actual pinned right-Clifford conventions the normalized volume sends true radical theta degree \(r\) to \(16-r\), with precisely \(\delta^{8-r}\) times a signed permutation and a unit active action. Applied to the sealed integral contraction-kernel lift of the ordinary class, the volume is divisible by \(\delta^5\). Adding or subtracting it therefore gives two integral generic eigenlifts of the **same** wave. Each matched saturated eigenimage presentation retains the full 256-wave first normal on this trait. They do not give independent null waves or an integral direct sum.

## Signed volume in the reduced and full theta conventions

Use the order radical \(0,\ldots,15\), then active \(0,\ldots,15\); \(a=0,\ldots,7\) is paired with \(b=15-a\) and \(h_b=h_a\). Pair ordering \((0,15,1,14,\ldots,7,8)\) is even in each block. On the packed **dual** radical mask \(m\), the actual radical right derivative is
\[
 R_i=(-1)^{|u|}\bigl(W_i-\delta h_i\,\mathrm I_{15-i}\bigr),
\]
where \(W_i\) is exterior insertion on that mask, \(\mathrm I_i\) is its contraction, and \(u\) labels the right active Fock factor. This is the signed action of the [normal-operator checker](p05_full32_cartan_regular_lorentz_operator_gate-20261203.json), not the untransported same-symbol convention. True radical theta degree is \(r=16-|m|\). The active parity in \(R_i\) commutes with the operations on \(m\) and appears sixteen times in the radical volume, so it cancels there.

Off-pair anticommutators vanish. The oriented exterior Clifford product in each pair is \(R_aR_b+\delta h_a\), not the unsymmetrized \(R_aR_b\). In pair order it is
\[
 W_aW_b+\delta h_a(N_b-N_a)+\delta^2\mathrm I_b\mathrm I_a .
\]
It exchanges the empty and full pair states with respective factors \(1,\delta^2\); it fixes the two single states with factors \(-\delta h_a,+\delta h_a\). Thus after all eight pairs the output mask is \(m'=\{15-i:i\notin m\}\), the unnormalized power is \(\delta^{|m|}\), and the sign is the product of the single-state signs and the two exterior reordering signs from \(m,m'\). The active pair volume is \(A_a A_b+h_a=h_a(2N_a-1)\) on the right Fock factor. Its product is \((-1)^{|u|}\), since \(\prod_{a=0}^7 h_a=1\). It leaves the radical mask fixed.

The split active bilinear is constant. Restoring the physical left active simple is a momentum-independent Morita identification on this trait. The observed right active volume is even and commutes with the left simple; a possible left parity in the graded tensor convention cancels in a 16-factor volume. The packed complement and \(\delta\)-power are therefore unchanged on restoration. This is why high packed dual-mask size here means *low* actual radical theta degree.

Both block Gram determinants are \(1,\delta^{16}\), respectively; the sign in the full Clifford-volume square is \((-1)^{496}=+1\). Thus \(B^2=\delta^{16}\). With the physical \(q=-4\delta\), choose \(\sqrt c=4^{-8}\) in these orientations, so \(\mathcal J=B/\delta^8=B/(\sqrt c\,q^8)\); the other constant choice swaps sign names. The checker compares the signs with the actual slot routines, tests all 256 active masks, and verifies the complemented mask, power, sign and square on all 65,536 radical masks.

## Integral eigenlifts and genuine gauge

Take the sealed representative \(x=w-\delta h\) from the [pinned membership witness](p05_full32_cartan_pinned_wave_membership-20261204.md), with \(\iota_p x=0\). Its \(w\) has count three and hence actual radical theta degree at most three. The solution \(h\) can be taken using the integral **coefficient-only** right inverse of \(\iota_p\) on the rank-288 target. It does not mix theta degrees. Then \(\mathcal Jx\in\delta^5(I_{3,R}\otimes T_\theta)\), still in \(\ker\iota_p\). Both fields \((x_+,0),(x_-,0)\) with \(x_\pm=x\pm\mathcal Jx\) are genuine integral pullback fields; \(\mathcal J x_\pm=\pm x_\pm\) over the fraction field and \(x_+\equiv x_-\equiv x\bmod\delta\).

On the generic trait the actual relative gauge elimination gives the ideal field quotient with incoming gauge \(d_p(I_{2,K}\otimes T_\theta)\). The right volume acts only on theta and anticommutes with each right \(D_i\), hence with \(d_p=\lambda^i D_i\); it **preserves the genuine incoming ideal gauge image** over \(K\). It commutes with all left charges and is connected-little-group invariant. It also commutes with the coefficient contraction. Thus the two sign images in the generic contraction-kernel quotient are genuine complementary eigenspaces there. The equation map interchanges the volume signs on degree four because of the anticommutation. None of this asserts that the normalized volume itself is an endomorphism of the full integral gauge quotient.

## Matched equations on the trait

Write \(E_R\) for the actual field/gauge lattice and \(S_R\) for the [saturated equation target](p05_full32_cartan_saturated_equation_target-20261203.md). The sealed normal gives \(D_K:E_K\simeq S_K\), \(D\) injective on \(E_R\), and \(\delta S_R\subset D(E_R)\). For each generic sign image \(U_{\pm,K}\), take the field and equation lattices separately:
\[
 E_{\pm,R}=E_R\cap U_{\pm,K},\qquad
 S_{\pm,R}=S_R\cap D_K(U_{\pm,K}).
\]
These saturations use the actual gauge quotient and actual ambient equations. Both inclusions stay injective after reduction on this DVR. Also \(D(E_{\pm,R})=D(E_R)\cap S_{\pm,R}\), so \(\delta S_{\pm,R}\subset D(E_{\pm,R})\); no thicker orders are introduced. They are preserved by the actual charge and regular stabilizer operators, by generic invariance and intersection with the preserved lattices.

Each reduced field kernel injects into the full 256-dimensional ordinary wave and contains the same nonzero sealed class. The active Clifford algebra forces its invariant image to be the entire wave. Thus both sign choices separately have 256 simple normal orders and the same included ordinary first normal. In fact \(D(x_\pm)/\delta\) differs from \(D(x)/\delta\) by an element of \(\delta^4 S_R\). This comparison uses the saturated equation targets, not an identification of all degree-four cohomology with physical equations. The two signs have disjoint generic field images but their special-fibre images meet in the ordinary wave. Their lattice sum is therefore not saturated. No global carrier, generic simplicity of either eigenimage, or kinetic pairing follows.

[Signed receipt](p05_full32_cartan_pinned_theta_eigenlifts-20261204.json) · [Checker](../../../scripts/offshell11/p05_full32_cartan_pinned_theta_eigenlifts.py).
