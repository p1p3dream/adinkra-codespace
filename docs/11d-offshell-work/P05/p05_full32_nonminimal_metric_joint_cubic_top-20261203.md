# One common nine-rotation extension of the pinned metric Euler top

**Result.** The enlarged theta-seven pinned-top cubic test passes. The single compact-invariant tensor \(Y_7=-\Theta y_6\), with \(y_6=(d_kx)_{\theta^6}\), satisfies the cubics for all nine rotations on the same tensor. It is **not** an Euler output. Its lowest closure failure cannot be canceled by any degree-five term while this particular \(Y_7\) is kept fixed.

## The exact extension with the full spectator

Set \(x=\Phi(\ell^2)\) as before and let \(\Theta\) denote the universal covariant spin-spectator theta multiplier. Use the lambda-four, theta-six part \(y_6=\Phi_0(E_{\rm met}(k)\ell^2)\) of \(d_kx\). It is compact invariant at the fixed \(k\). For a radical word \(a\) of length six the necessary Euler condition on \(Y=d_k v\) is
\[
 aY=-(\partial a)d_kx .
\]
Indeed \(a\) is even and \(\partial a\) is odd after a spectator contraction. The raw Euler \(d_kx\) has radical count five, so \(a\,d_kx=0\). Consequently
\[
 a(-\Theta y_6)=-(\partial a)y_6 .
\]
This is exactly the prescribed top in theta degree seven. The radical spectator has count six and the active spectator has count five; the top with six radical thetas therefore lies in the radical-spectator, zero-radical-lambda slot. No constraint is imposed here by deleting lower radical-theta or mixed lambda slots. The displayed product directly supplies an actual polynomial in the enlarged space modulo the ordinary ideal.

For every transverse \(e\), the geometric vector action is \(N_e k=0\), \(N_e\ell=e\), \(N_e u=-(e\cdot u)k\) on transverse \(u\). Hence
\[
 N_e^3(\ell\otimes\ell)=-3(e\cdot e)\,k\odot e.
\]
The right side is actual metric gauge and is killed by \(E_{\rm met}(k)\). The checker verifies this identity with nine formal transverse coefficients, including all mixed cubic terms. The finite comparison and its projection to fixed theta degree are equivariant for the little group, so \(N_e^3 y_6=0\). Finally \(\Theta\) is a covariant multiplication map with the spin spectator; equivalently it is an invariant tensor for the combined action. It follows that
\[
 \mathcal N_e^3(-\Theta y_6)=-\Theta N_e^3y_6=0
\]
on this one tensor for arbitrary \(e\). Polarization gives the joint cubics. This is not averaging a solution for one direction, and it uses no theta or lambda term of the previous one-direction completion.

## The concrete closure failure of this choice

Write \(d_k=q_0+M_k\), where \(q_0=\lambda\partial_\theta\) and \(M_k\) is the momentum wedge. The lowest Euler block obeys \(q_0 y_6=0\) by the exact chain comparison. Hence
\[
 q_0 Y_7=-\lambda_{\rm sp}y_6 ,
\]
where \(\lambda_{\rm sp}\) labels the same external spin spectator. This is nonzero by the [saved literal Majorana-frame evaluation](p05_full32_nonminimal_metric_five_radical_euler-20261203.md): at \(\lambda=e_{16}+i e_{18}\) take spectator dual to \(16\) and the theta word \((1,2,4,7,14,31)\). The spectator contraction of \(\lambda\) equals one there. Thus this closure component is the negative of the already certified nonzero coefficient, up to its stated common comparison scales.

In fact the same point and word rule out repairing **this** \(Y_7\) by a lower-degree \(Y_5\). At the active point, the actual Majorana \(C(\Gamma_0-\Gamma_1)/2\) symbol gives a momentum wedge supported only in \(\theta^{16},\theta^{18}\); neither is in the indicated six-letter word. Thus \((M_kY_5)_{(1,2,4,7,14,31)}=0\) at this point for every \(Y_5\), without any assumption on its covariance or closedness. The checker reads that matrix row support and the archived nonzero coefficient; it does not recompute the earlier Euler fit.

The remaining candidate must therefore modify the theta-seven nuisance slots as well. In the first closure equation write \(Y_7=-\Theta y_6+\Delta_7\), with \(\Delta_7\) of zero pinned top; then it must solve
\[
 q_0\Delta_7+M_kY_5=\lambda_{\rm sp}y_6
\]
under the same joint cubic and compact constraints. The exhibited tensor solves only the enlarged pinned-top test, not this closure system or membership in the actual Euler image. The nonzero witness for the specific extension gives no exclusion with arbitrary \(\Delta_7\).

[Exact joint cubic and closure witness](p05_full32_nonminimal_metric_joint_cubic_top-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_nonminimal_metric_joint_cubic_top.py).
