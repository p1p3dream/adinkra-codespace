# Spinor-input charge compatibility holds up to homotopy on the pinned trait

**Result.** For every radical charge and every input in the selected trace spinor family, both presentation-map identities hold with explicit, compatible polynomial homotopies. This is an individual-charge result on the pinned trait. It does not check the brackets of those homotopies, extend the action to a changed gravitational complex, or give an off-shell completion.

## Fix charge and trace conventions

Let \(R_i(\delta)=R_i+\delta M_i\) in the pinned opposite-null direction. On dual radical words \(R_i\) is signed wedge and \(M_i\) is signed contraction with \(h_{i,15-i}=h_i\), in the same active parity convention as the [trace length-one receipt](p05_full32_cartan_omega_trace_length_one-20261203.md). The canonical wedge/contraction pairing gives
\[
 \{R_i(\delta),R_j(\delta)\}=2\delta h_{ij},\qquad
 dR_i(\delta)=-R_i(\delta)d .
\]

Use the literal compact gamma-trace basis \(b_s\) from the selected partner test. For a vector coordinate \(v\), the forward map is \(A_i(s,v)=h_i(b_s)_{v,15-i}\): the factor \(h_i\) undoes the invariant spinor pairing used to package the charged outputs. It is not an independently normalized Clebsch table. Solve exactly for the return maps \(B_i:U\to V\) from
\[
  B_i A_j+B_j A_i=2h_{ij}1_V.
\]
The common linear system has rank 256 for each vector output coordinate. The checker verifies all 20,736 ordered charge/vector coefficients and records the rational \(B_i\). Uniqueness with invariant \(h\) fixes the compact covariance of the return map.

The presentation generators have \(d s_\chi=\delta e_\chi\) and \(d s_V=\delta^2 e_V\), and their images in Cartan cochains are \(f(e_\chi)=\chi\), \(f(s_\chi)=p\), \(f(e_V)=\omega\), and \(f(s_V)=t\). The odd charge takes \(e_\chi\) to \(\delta B_i e_V\) and \(s_\chi\) to \(-B_i s_V\). Both signs follow from the graded chain rule. The homotopy is even in supersymmetry parity and lowers ghost degree by one; the convention for the difference of the two odd maps is \(dH-Hd\).

## Solve the literal null condition, then construct both homotopies

For the chosen spinor input put
\[
 Y=R_i(\delta)\chi-\delta B_i\omega,\qquad
 Z=R_i(\delta)p+B_it .
\]
Since \(dp=\delta\chi\) and \(dt=\delta^2\omega\), \(dZ=-\delta Y\). The null coefficient \(Z_0=R_ip_0+B_i z\) is therefore closed. It is evaluated from the actual sealed \(p_0,p_1,z,u,\omega\); no replacement by representation counts or by arbitrary trace representatives is made.

The count-two ghost-one cochains in the joint spinor-input spectator have bidegrees \(40,18\). The exact stabilizer kernels match the independent compact character dimensions at the dense Cartan orbit. The literal \(Z_0\), with 11,709 supported coordinates, leaves the genuine incoming rank at 49. The receipt gives \(s_0\) with \(d_0 s_0=Z_0\) on every evaluated row. Density then proves the identity globally in the Cartan coefficient ring.

Define
\[
 H_i(s_\chi)=s_0,\qquad H_i(e_\chi)=\frac{d s_0-Z}{\delta}.
\]
The numerator has zero constant coefficient, so this is a regular polynomial with no pole. This chooses the two homotopies together rather than pinning an arbitrary solution to the first identity. In particular
\[
 H_i(e_\chi)=D s_0-Z_1-\delta Z_2.
\]
The checker verifies every momentum coefficient of
\[
 dH_i(e_\chi)=R_i(\delta)\chi-\delta B_i\omega,\qquad
 dH_i(s_\chi)=R_i(\delta)p+B_it+\delta H_i(e_\chi)
\]
by exact evaluation. A different leading primitive can change the compatible homotopy choice, but no higher-order obstruction remains for these individual spinor inputs.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_spinor_input_homotopies.py) and [exact receipt](p05_full32_cartan_spinor_input_homotopies-20261203.json).
