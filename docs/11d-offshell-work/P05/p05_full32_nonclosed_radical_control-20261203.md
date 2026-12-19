# A bounded strict charge module with a genuine nonclosed radical-word image

The [Fredholm word test](p05_full32_fredholm_word_crossing-20261203.md) requires a prospective single physical kernel to lie in the closure of a two-radical word image but not in the image. This distinction actually occurs on fixed Hilbert spaces with bounded analytic strict charges and transverse Spin(9) covariance. It does not require unbounded charges or a non-Hausdorff quotient. This is a charge-module control, **not** the construction of a kinetic or an off-shell supergravity theory.

Let U be the real Euclidean 16-dimensional radical-label space with its Spin(9) spinor action. In each slot n>=1 take the tensor product of the regular Clifford algebra Cl(U), an ungraded two-dimensional space, and the exterior algebra of U. Complete the sum of slots in the ordinary Hilbert l2 norm (orthonormal word bases; complexify for analytic delta). Let c(v) be left Clifford multiplication, Gamma its word parity, r(delta) the matrix with rows (0,delta) and (1,0), and d_n=1/n. On this active-reduced space put

    q_n(v) = c(v) tensor r(delta) tensor 1
             + Gamma tensor 1 tensor d_n iota(v).

Its parity is Clifford word parity times exterior parity. Both summands are odd, but the tensor formulas above are ordinary matrix products, with the Gamma already implementing the required sign. The Clifford term squares to delta times the squared norm of v; the contraction term squares to zero; the mixed anticommutators cancel because Clifford multiplication anticommutes with Gamma. Polarization gives all radical brackets. On each bounded delta disk the norms are uniform in n; the operators are norm-holomorphic, in fact affine in delta. Rotations act by the induced actions on Clifford words and exterior forms and leave r, the weights, and the two vacua invariant. Restoring the active simple S means tensoring with it, acting on S by the sixteen active generators and multiplying the radical action by active parity. Thus all 32 normal-trait charges close strictly before imposing any equation. No Lorentz extension off the two-dimensional momentum plane is asserted.

## One vector works for every orthonormal radical pair

Write b_n=d_n times the tensor of the Clifford identity, lower r-slot, and exterior vacuum. This is square-summable and invariant under the transverse Spin(9). At zero r kills the lower slot and contractions kill the vacuum, so every radical charge kills b. For an orthonormal real pair v,w let W=q(v)q(w). At zero its leading Clifford-Clifford term vanishes because r(0)^2=0, and

    norm W_n <= 2 d_n + d_n^2.

Nevertheless every finite truncation of b is an actual W-image: use in its n-th slot d_n^(-1) times the Clifford identity, lower slot, and w wedge v. Only the two contractions act, giving exactly b_n. The truncations converge in the field norm to b. On the other hand any supposed full preimage must have n-th norm at least d_n/(2d_n+d_n^2) >= 1/3, so cannot belong to l2. This proves closure without membership. The same estimates apply before active extraction. The active span of b is one copy of the desired 128|128 charge and transverse module. It is **not** a certified Euler kernel: there are many vacuum sequences here, and no equation has selected this one.

The [checker](../../../scripts/offshell11/p05_full32_nonclosed_radical_control.py) tests the signed operator formulas and the finite-support preimages for all 120 coordinate pairs; the analytic norm estimates establish the assertion about the complete space. [Receipt](p05_full32_nonclosed_radical_control-20261203.json), SHA-256 a790359a2114e9becffb2e30cd88e30b9489f55841febdc20187b5df160b0c3f.

**Next gate:** exhibit or exclude a bounded Ward map to the actual opposite continuous dual with closed Fredholm range and exactly this active span as kernel. Only after a central map passes should one fit the first normal crossing, conserved sources and a full momentum extension. Choosing an orthogonal projection onto b by hand does not certify the Ward equations.
