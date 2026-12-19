# The scalar attachment removes the extra equation line but needs a new spinor

**Result.** On the pinned trait, the scalar length-two attachment removes the known extra count-five scalar equation line without changing the ordinary field image or its first-normal readout. Its actual leading radical charge image is **nonboundary** in the count-four spinor channel. This is a different channel from the count-five trace spinor already supplied by the vector attachment. The test does not determine the new spinor's full-trait torsion length or construct a supersymmetric enlargement containing it.

## Scalar attachment and ordinary readout

Use the actual \(\sigma,u_s\) from the [scalar order-two certificate](p05_full32_cartan_lorentz_scalar_parameter_order_two-20261203.md). The replay binds \(\omega_s=Du_s\) to its literal augmented-minor column and checks the coefficients in
\[
 t_s=\sigma+\delta u_s,\qquad d_Bt_s=\delta^2\omega_s,\qquad d_B\omega_s=0.
\]
Use the regular coefficient sections of polynomial degrees two and three from the [vector attachment](p05_full32_cartan_changed_vector_complex-20261203.md) to define gravitational lifts \(T_s,W_s\). In the ideal complex put
\[
 h_s=\delta^2W_s-d_AT_s,\qquad g_s=d_AW_s,\qquad dh_s=\delta^2g_s.
\]
At null, \(h_s(0)\) is the negative connecting image of the nonboundary \(\sigma\). The class of \(g_s(0)\) is the connecting image of \(\omega_s\), which is exactly \(-13559725666106081280\) times the previously sealed count-five extra scalar generator modulo boundary. The ordinary gravitational \(H^3\) has no count-five component, so this connecting line is injective. The Cartan count-five scalar \(H^3\) is one-dimensional and its \(H^4\) vanishes in this multiplicity, so this is precisely the known extra line, not a second one.

Adjoin a scalar field \(E_s\) and parameter \(S_s\) with \(dE_s=g_s\), \(dS_s=\delta^2 E_s-h_s\). At null the nonboundary \(g_s(0)\) prevents an \(E_s\) field cycle, while \(dS_s(0)=-h_s(0)\) cancels the unwanted field class. In degree four this removes the one scalar equation line. Both cancelled classes map to zero in ordinary gravitational cohomology. The chain map extends by \(E_s\mapsto W_s\) and \(S_s\mapsto T_s\), so the ordinary field image and its first normal are unchanged. The scalar pair is independent of the previously attached vector and spinor channels by compact type and count.

## Literal leading spinor test

Apply the null radical derivatives to the actual \(\omega_s\), packaging all sixteen with the invariant spinor metric. The result \(R_i\omega_s\) is closed and has 750 evaluated entries in the ghost-three count-four spinor channel. The genuine ghost-two Cartan source bidegrees are \((31,40,12)\), matched by exact stabilizer kernels on the dense orbit. Rational kernel values are checked against every literal equation after modular reconstruction.

The genuine incoming rank is \(55\), and adjoining the literal radical output gives \(56\). A characteristic-zero augmented minor has determinant
\[
 -2031351830005689519964440942057168568320 .
\]
Thus the leading spinor is a nonboundary. The gravitational ghost-three cohomology is absent in this count-four channel, so its connecting class is also nonzero in ideal ghost four, up to the odd connecting-map sign. The previously attached vector's trace-spinor equation lies in count five and cannot cancel it. The unchanged leading radical action therefore needs a separate spinor partner for this scalar attachment.

This is a central-fibre partner test. It does not decide whether \(\delta\), rather than \(\delta^2\), kills the corresponding full-trait charge class.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_scalar_attachment_partner.py) and [exact receipt](p05_full32_cartan_scalar_attachment_partner-20261203.json).
