# Exact one-gauge domain for the pinned 85 correction gate

**Result.** The simultaneous contraction/plus correction domain is now parameterized over the actual pinned fraction field with **125 scalar coordinates before output dependencies**, not 529. Its two exceptional pole-tail columns and 123 regular raw even columns are specified below. The pole block has exact rank six and the first separate regular block has rank four. The full \(AD(F)\) versus \(Ay\) membership test is **not** decided.

## One generic gauge and the two possible pole orders

After eliminating the scalar relative field over \(K=\mathbb Q((\delta))\), let \(a'\) denote the resulting ideal field. If its class has a contraction-kernel representative and is plus, apply \(P_+=(1+\mathcal J)/2\) to that representative over \(K\). The coefficient contraction commutes with \(P_+\), and \(\mathcal J\) takes \(d_A(I_2)\) to itself since it anticommutes with \(d_A\). Thus one rational ideal gauge suffices to place \(a'\) in both *raw* kernels. Conversely, a common raw representative implies both quotient conditions. The gauge need not be regular. In the active-Morita compact scalar block, its total grade can be taken to be five: theta complement with its normal power, coefficient contraction with momentum, and gauge respect the graded comparison. The generic ideal parameter has count at least one. Thus order \(-2\) (count one) and order \(-1\) (count three) are the only negative orders. Any nonnegative part can be absorbed into the regular ideal field without changing its genuine class or equation image. This removes 72 of the former 79 gauge coordinates, leaving one and six at orders \(-2,-1\).

For the actual relative scalar parameter choose the sealed lifts \(\widetilde\sigma,\widetilde u_s\) of \(f(s_s)=\sigma+\delta u_s\), and choose \(\widetilde f(e_s)=d_1\widetilde u_s\), valid because \(\pi d_1\widetilde u_s=f(e_s)\). The relative differential is \(\delta^2\). Write \(\rho\) for the regular scalar relative field coefficient, \(x\) for its regular ideal field remainder, and \(\eta_1,\eta_3\) for the two homogeneous negative ideal gauge terms without their powers of \(\delta\). The common raw candidate is
\[
 x-\delta^{-2}t_0-\delta^{-1}t_1,\qquad
 t_0=\rho\,d_0\widetilde\sigma+d_0\eta_1,\qquad
 t_1=\rho(d_1\widetilde\sigma+d_0\widetilde u_s)+d_1\eta_1+d_0\eta_3.
\]
No unspecified further coefficients of the relative slot occur. Both \(t_0,t_1\) are literal ideal cochains. Their pole equations are \(\iota_k t_0=0\), \(\iota_k t_1+\iota_b t_0=0\), with \(b=-\text{word }6\), not \(+\ell\).

The checker reads all 64 order-\(-2\) and 8,512 order-\(-1\) compact scalar coordinates. The former matrix is zero, the latter has exact rank six on the ordered eight coordinates \((\rho,\eta_1,\eta_3[0],\ldots,\eta_3[5])\). The saved exact kernel is two-dimensional, and a nonzero relative coordinate survives. This is the literal contraction system, not a count bound. Applying the already certified sign formula at fixed radical lambda degree \(r\) pairs total counts \(N\leftrightarrow16+2r-N\); negative counts' partners are fixed by these two pole vectors, not deleted. An independent regular control on the order-zero target from radical lambda degree three takes all 22,784 raw rows. It has rank four on its six inputs and determines the four leading regular coordinates in that block from the two pole variables; both pole parameters survive.

## Solving the remaining coefficient and parity constraints

The regular part need not be obtained by scanning positive-order jet equations. Let \(H(u)\) be the constant coefficient section from the transverse formula. It applies to any transverse, gamma-traceless vector-spinor \(u\), with \(\iota_k H(u)=u\) and \(\iota_b H(u)=0\). For a pole-kernel pair, \(u=\iota_b t_1\) is transverse to \(k\), because
\[
 \iota_k\iota_b t_1=-\iota_b\iota_k t_1=\iota_b^2 t_0=0.
\]
Antisymmetry and the Clifford trace give the other conditions on \(u\). Put
\[
 U_{\rm pole}=-\delta^{-2}t_0-\delta^{-1}t_1+H(\iota_b t_1).
\]
Then \(\iota_p U_{\rm pole}=0\) identically. The true radical theta degrees of its three terms are at most one, three and three, respectively. Thus \(\mathcal J U_{\rm pole}\) is regular even after the displayed negative powers. The common **plus** representative \((1+\mathcal J)U_{\rm pole}\) has exactly the specified negative jets. Subtracting it leaves a regular raw plus contraction-kernel vector. Conversely, adding any such vector lifts to an actual regular \(J\) correction with the prescribed relative slot, on adding back \(t_0/\delta^2+t_1/\delta\) and the chosen lift of the relative field. This proves exhaustiveness and retains the full affine freedom for the eventual physical target.

There is a constant-kernel description of the regular part. For \(w\in\ker\iota_k\) define
\[
 G(w)=w-\delta H(\iota_b w).
\]
For a regular \(z\in\ker\iota_p\), the inverse is \(z+\delta H(\iota_b z)\): \(\iota_k z=-\delta\iota_b z\) and \(\iota_bH=0\). Both maps commute with the right-volume reflection and preserve total grade, since \(H\) is coefficient-only. This identifies the regular raw plus domain exactly with the plus part of the constant coefficient kernel, not just a sublattice of convenient trial lifts. The graph identity and bidegree shift were checked on 1,440 literal projected kernel generators. Its coefficient dimensions by radical lambda degree are \((128,560,432,0)\). Compact character and existing reflection give **123** regular plus coordinates. The sole nonempty middle block is count nine, radical lambda degree one; its 34-dimensional compact space splits with trace zero, leaving 17 plus coordinates.

The reflected pole-tail correction starts at order at least four, so no reflected pole term can contaminate the first two raw regular jets. This follows directly from the theta-degree bounds and the normal powers in the volume formula.

Thus there are **123 regular plus inputs and 2 pole-tail inputs**, before dependencies in the projection to the actual gauge quotient or in the equation output. The two special equation columns can be formed without any Laurent relative field gaps: since \(d_0t_0=0\) and \(d_0t_1+d_1t_0=0\), their formula is
\[
 D(1+\mathcal J)U_{\rm pole}
    =(1-\mathcal J)\bigl(dH(\iota_b t_1)-d_1t_1\bigr).
\]
The regular columns are \(D(1+\mathcal J)G(w)\) from one representative per non-self reflected pair and \(D G(w)\) on the plus part of the middle block.

## Physical augmentation still needed

The previously bound physical row of \(Ay\) is \(-1184159243713904640\). One regular column in the 125-coordinate domain has \(AD\) read \(-12312\), so that row alone has rank 1 both before and after augmentation. This row names neither 85 membership nor an eigenfactor. The remaining literal map is \(AD\) evaluated on the eight graded regular block bases and the two explicit reflected pole-tail columns above, appended to the **full** \(Ay\) vector. That image calculation is independent of the now-solved simultaneous contraction/plus domain. After odd reflection on degree four, the complete comparison has at most 610 compact scalar target coordinates on these 125 inputs, before any target relations. The orbit-basis preflight prices 4,245,742 raw stabilizer transitions before orbit or relation reduction; this is not a bound on subsequent elimination or on the cochain operator. The largest single remaining source assembly is count nine, radical lambda degree one, with 25,578 raw weight coordinates and 1,133,662 stabilizer transitions before reduction. Its output is on the actual ideal equation lattice (no artificial equation gauge). No other eigenvalue or old target row was reprobed.

[Exact pole matrix](p05_full32_cartan_85_joint_poles-20261204.json) · [Regular rank-four control](p05_full32_cartan_85_joint_order_zero-20261204.json) · [Solved-domain receipt](p05_full32_cartan_85_joint_parameterization-20261204.json) · [Remaining AD price](p05_full32_cartan_85_joint_ad_price-20261204.json).
