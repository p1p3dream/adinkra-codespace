# One propagating active simple in unequal opposite normal charts

30 November 2026.

There is a regular, torsion-free **local** control with actual null kernel \(128\mid128\), nondegenerate normal wave pairing on that kernel, and no modes away from the shell in its normal chart. It passes the paired socle-line quotient test exactly. It fails a different necessary condition: the opposite charge modules are not related by the continued Lorentz boost. This locates precisely which hypothesis prevents turning the control into a finite Lorentz-covariant off-shell system. No BF-only attachment or frozen-carrier replay enters.

## A one-sided lattice, with strict charges and no gauge

Use the two normalized curves \(p_\pm(s)=\pm((1+s)e_0+e_1)\) and a paired active Clifford simple of dimension \(128\mid128\), regular through \(s=0\). The active block is a unit Clifford factor in these charts. At null it can be identified as a graded compact charge module with the authenticated \(44+84\mid128\) active simple. That assertion is about its representation types, not an identification of old component fields or a pullback of the old action.

On the 16 radical directions take the regular exterior modules \(V_\pm\) with charges \(\delta_{n,\pm}=\iota_n\pm s\,\varepsilon(b(n,-))\). Now keep \(X_-=V_-\), but let \(X_+=L_+\), weighting only the plus top exterior degree by \(s\). The lattice inclusion
\[
 J:L_+\longrightarrow V_+,\qquad
 J|_{\Lambda^{<16}}=I,\qquad J|_{\Lambda^{16}}=sI
\]
intertwines strictly: contraction out of the weighted top acquires \(s\), while wedge into the weighted top loses the original factor of \(s\). This specifies polynomial radical arrows in the fixed lattice coordinates, including at \(s=0\). Both field modules are centrally free; the actual gauge is zero and there is no field torsion. The unchanged active factor restores all 32 local charge labels with its separate Ward pairing.

Let \(\mathcal B\) be the opposing perfect Berezin pairing of \(V_-\) and \(V_+\), with the standard graded active tensor signs. Define the paired kinetic by
\[
 \mathcal K_+(u_-,u_+)=\mathcal B(u_-,J u_+),
\]
and use the parity-appropriate formal transpose at the minus chart. The two Ward identities follow from the perfect pairing and \(J\) intertwining. This is a one-sided restriction of the shared perfect form, **not** the off-diagonal double system which has two propagating simples.

## Both line quotients are explicitly Ward-dual

At \(s=0\) let \(\ell_+\) be the weighted top line and \(\ell_-\) the ordinary degree-zero line, now suppressing the active Clifford factor. These are actual right and left kinetic kernels: the image of \(J_0\) consists of all ordinary degrees below 16, and its annihilator under the top pairing is degree zero. Both lines are compact trivial and even, with zero radical action. They are buried: the plus weighted top is reached by the surviving wedge from degree 15, and the minus vacuum by contraction.

Removing the lines leaves the module of degrees \(0,\ldots,15\) on the plus side and of degrees \(1,\ldots,16\) on the minus side, with contraction wherever the source and target degrees survive. The Berezin complement pairs plus degree \(j\) with minus degree \(16-j\), nondegenerately. This is an explicit opposite Ward dual identification. It also matches every successive radical layer, not merely dimensions: powers of the radical image retain degrees \(0,\ldots,15-r\) and \(1,\ldots,16-r\) respectively, which pair with the complementary ascending filtrations. The full reduced socle/top dimensions are \(2/16\) and \(1/1\), and after removing the lines they become \(1/16\) and \(16/1\).

At \(s\ne0\), \(J\) and hence the kinetic are invertible. At null \(J'(0)\) sends the weighted top to ordinary top, which pairs perfectly with the opposite vacuum. In active-simple units the crossing is one nonzero scalar. Restoring the active factor gives **\(128\mid128\)** kernel and **\(128\mid128\)** normal crossing rank. Thus there is one genuine simple pole in this local control, unlike in the [buried torsion model](physical-fk-full32-buried-torsion-pair-20261130.md).

## The explicit opposite-transport failure

No identification induced by a continued Lorentz boost can take these two null charge modules into one another: their full socle and top dimensions differ before removing the line. The stronger directional test shows where the global proof would need such an identification.

For a nonzero radical direction \(n\), the minus contraction complex is acyclic. On the plus chart, cancel the same contraction pairs in the truncated regular module. Its only residual line is represented by \(\iota_n\omega\) in degree 15, since the last incoming top contraction was removed. Adding the weighted top leaves an effective map between those two remaining lines:
\[
 \iota_n\omega\longmapsto b(n,-)\wedge\iota_n\omega
 = b(n,n)\omega.
\]
This cancellation can be done in any directional chart with a unit coordinate \(n_i\), using the contraction homotopy supplied by the dual basis covector divided by \(n_i\). In the resulting local two-line complex the differential is multiplication by the quadric equation, up to units and line-bundle trivializations. Its cokernel therefore has generic rank one on the reduced directional quadric, while the minus cohomology is zero there. It is important that the **pointwise** isotropic plus differential has two kernel-mod-image lines, whereas the **sheaf** has only one generic rank on the quadric. The two signs give directional sheaf ranks \(1\) and \(0\), exactly the equality missing from the [finite Lorentz no-go](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md).

The positive local wave crossing therefore does not contradict the finite Lorentz theorem. It is a boundary control that retains strict charges, flat fields and paired kinetics, but deliberately uses nontransportable opposite frames. It provides neither a polynomial Lorentz gauge on all eleven momenta nor an old-action completion. No search over kinetic coefficients in these two frames can fix their opposite module mismatch.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-one-sided-wave-pair-exact.json) and [checker](../scripts/fk/seal_component_full32_one_sided_wave_pair.py) verify strict polynomial Clifford closure, both Ward identities, a simple normal elementary factor, and isotropic/nonisotropic directional ranks on a four-radical control. The full-size crossing and directional mismatch are the factorized algebraic arguments above.
