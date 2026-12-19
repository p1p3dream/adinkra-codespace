# A buried one-simple gauge module passes opposite pairing but has zero wave residue

30 November 2026.

Here is a concrete changed **local normal-chart** presentation that has one buried null line after active matrix extraction, and an actual Ward pairing of the quotients by the lines at opposite momenta. Its polynomial gauge loses exactly \(128\mid128\) directions at null after restoring the active Clifford factor, with no nonnull Euler modes. The null kernel has the ordinary compact types and correct parity. However, it is reduced-shell field torsion and its normal wave pairing is identically zero. It is not a physical off-shell lift. The result shows that the one-line quotient test alone does not guarantee physical propagation, even for a line in a nonsplit extension rather than an appended spectator.

## Normal chart and the free cover

Use the normalized complex local chart with normal parameter \(s\) and 16 radical labels \(N\), the compact \(\operatorname{Spin}(9)\) spinor. The two Clifford orders \(A_\pm\) have generators \(x_i\) with \(x_i^2=\pm s\) and mixed anticommutators zero. The active \(256\)-dimensional simple is kept separate; at null it can be taken to be the authenticated ordinary active module with compact types \(44+84\mid128\). The compact action on the radical Clifford blocks below is the lift of the orthogonal action on \(N\).

Let \(B\) and \(C\) be the two \(128\)-dimensional blocks of the complex Clifford-16 simple, assigning \(B\) odd and \(C\) even. Denote the constant arrows of an orthonormal Clifford generator by \(c_i:B\to C\) and \(c_i^\#:C\to B\); they satisfy \(c_ic_i^\#=I_C\) and its reverse. On the normal lattice the \(B\to C\) arrows are \(c_i\) and the \(C\to B\) arrows are \(\pm s c_i^\#\), so the full polarized Clifford identities hold over the chart.

Define the compact relation space
\[
 K=\ker(N\otimes B\xrightarrow{c}C),\qquad \dim K=1{,}920,
\]
and use \(K^\vee\) as an even compact twist. This is only a choice of local multiplicity, not an added null gauge imposed by hand. Let \(W_\pm=(B\oplus C)\otimes K^\vee\) with those lattice arrows. Let the free raw cover \(P_\pm=A_\pm\otimes B\otimes K^\vee\) map onto \(W_\pm\) by
\[
 \pi_\pm(a\otimes b\otimes t)=a\cdot(b\otimes t).
\]
It is strict and equivariant. An explicit even \(R\)-linear section \(j_\pm\) takes the \(B\) block into PBW degree zero, and takes \(c\in C\) to \(\frac1{16}\sum_i x_i\otimes c_i^\#c\), with the twist unchanged. These formulas use no inverse \(s\) or chosen individual direction. They give \(\pi_\pm j_\pm=1\). Put \(U_\pm=\ker\pi_\pm\) and \(E_\pm=1-j_\pm\pi_\pm\).

## An actual gauge with one buried torsion line

At \(s=0\), the kernel of the map on degree one is \(K\otimes K^\vee\); all PBW degrees two and higher map to zero, and degree zero maps isomorphically to \(B\otimes K^\vee\). Thus \(U_\pm/sU_\pm\) lies in the radical image of the free cover. Define \(\bar\phi\) on it by the evaluation trace on \(K\otimes K^\vee\) and zero on higher PBW degrees. It is compact invariant and kills \(J(U_\pm/sU_\pm)\), since at null each radical generator raises PBW degree. Choose \(u_0\) to be the normalized identity tensor in \(K\otimes K^\vee\) in PBW degree one, so \(\bar\phi(u_0)=1\). The degree-one Clifford relation is exact for all \(s\), so \(\pi_\pm u_0=0\) as a polynomial identity. The line is even with the chosen parity of \(B\).

Extend \(\bar\phi\) polynomially to \(\phi\) by projecting PBW degree one onto \(K\otimes K^\vee\) using the constant section of \(c\), and then tracing. Use the actual gauge map from \(P_\pm\oplus R\)
\[
 (z,a)\longmapsto (1-u_0\phi)E_\pm z+s u_0 a .
\]
Its image is exactly \(\{u\in U_\pm:\phi(u)\in(s)\}\), an actual charge-stable submodule, because the mod-\(s\) functional kills all radical images in \(U_\pm/sU_\pm\). The displayed parameter relations are \(a=0\), \(z\in j_\pm(W_\pm)\oplus R u_0\), obtained from the explicitly split section. The active charges are restored as the separate graded Clifford factor and preserve the gauge. This is a normalized local polynomial construction; it is not a claim that these frames glue to a full Lorentz-covariant eleven-momentum presentation.

For \(s\ne0\) the quotient is \(W_\pm\). At \(s=0\) there is an exact sequence
\[
 0\longrightarrow \ell_\pm\longrightarrow X_\pm\longrightarrow (W_\pm)_0\longrightarrow0,
 \qquad \ell_\pm=\mathbb C[u_0].
\]
It is the actual fibre sequence: before specialization the kernel of the readout is \(U_\pm/\operatorname{im}G_\pm\simeq R/(s)\), and the free quotient \(W_\pm\) admits a central section. The line is compact trivial, even and radical-trivial. It is **buried**: \(u_0\) is an actual PBW-degree-one image of the radical generators, and survives the same specialized gauge columns. In particular the extension does not split as a radical module; a split radical-trivial direct summand could not lie in \(JX_\pm\).

## Explicit opposite pairing, not just a socle balance

Add a free companion \(W_{\mp}^{\rm Ward\,\vee}\) to the raw module at each sign, leaving it ungauged. Its action is the Ward dual: for homogeneous \(f\), \((Q^\vee f)(v)=-(-1)^{|f|}f(Qv)\). This flips the Clifford square and gives the correct opposite sign. With the total null field
\[
 Z_\pm=X_\pm\oplus (W_{\mp}^{\rm Ward\,\vee})_0,
\]
the quotients by the buried lines are precisely \(Y_{\pm,0}\), where \(Y_\pm=W_\pm\oplus W_{\mp}^{\rm Ward\,\vee}\). The perfect opposite form on \(Y\) is evaluation across the two blocks with the formal sign: on parity \(a\) it is \(f_-(w_+)+(-1)^a f_+(w_-)\). This gives an actual intertwiner \(Z_+/\ell_+\cong(Z_-/\ell_-)^{\rm Ward\,\vee}\).

The null radical filtration of \(Y\) has two layers, with top \(B\otimes K^\vee\oplus C^\vee\otimes K\), and radical image and socle \(C\otimes K^\vee\oplus B^\vee\otimes K\). Evaluation identifies those layers with the opposite dual layers including their parity and compact representations. For \(Z\), the radical square is zero since all degree-two terms in the cover are gauged at null; its radical image and socle are enlarged by the one even compact line, while its top is unchanged. This is a nonsplit physical-line comparison, not just adding an equal-dimensional dual to a failed socle count.

The reduced free paired quotient \(Y\) has dimension \(983{,}040\). Pull the perfect paired form back by the readout from the actual raw fields to \(Y\). This polynomial normal-chart kinetic is gauge-null, has no nonnull Euler kernel, and has exactly the one reduced torsion line at null. Restoring the active factor yields a gauge drop and Euler kernel of \(128\mid128\); the even compact trivial twist of the line leaves the original active parity and types unchanged. This is a representation match, not an embedding of the actual old fields with their action.

## The first failure is the wave residue

The regular raw lift \(u_0\) is killed by the readout at every \(s\). Therefore it has identically zero normal crossing against every opposite solution. This is also forced for **any** regular action that annihilates the displayed gauge, since \(s u_0\) is one of its actual gauge columns. The authenticated ordinary crossing has rank \(128\mid128\), whereas this minimal buried torsion kernel has crossing rank zero. Thus even the nonsplit buried extension with the correct paired fibre quotients cannot reproduce the old quadratic waves. No global covariance or physical-action solve is warranted for this control.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-buried-torsion-pair-exact.json) and [checker](../scripts/fk/seal_component_full32_buried_torsion_pair.py) bind the [old crossing test](physical-fk-full32-null-residue-and-boundary-control-20261129.md) and verify the section, gauge descent, burial, Ward signs and crossing failure in a compact two-generator polynomial control. The general construction is the free-cover and trace argument above.
