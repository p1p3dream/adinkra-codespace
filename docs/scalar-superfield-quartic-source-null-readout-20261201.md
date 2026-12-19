# A regular null readout on the quartic constrained scalar source

1 December 2026. This is a kinematic map from the actual specialized polynomial source to the ordinary null solution representation. It is not a readout of waves of the quartic candidate.

**Review closeout (2026-12-01):** The repository and Documents copies were verified against the reported digest, and the kernel-equals-image proof was reviewed. This closes the whole-fibre readout question, not the kinetic problem. A proposed solution-only comparison must first specify its kinetic, its actual gauge quotient, and which hypothesis of the [strict paired-wave obstruction](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md) changes. Restricting the readout to solutions does not by itself change a hypothesis of that theorem.

## The source lift is not its image

Keep \(s=p^2\), the split normal ring \(O\), the [quartic source](scalar-superfield-quartic-source-physical-head-20261201.md) \(C'=C_\sigma\cap\ker(B^2-36s)\), and \(G'=\ker(F|_{C'})\). Use the unit-normalized \(F\). The actual polynomial sequence \(0\to G'\to C'\xrightarrow{F} I'\to0\) remains exact after reduction over \(O\) because \(I'\subset U_O\) is free. Also \(C'/sC'\hookrightarrow U_O/sU_O\) since \(C'\) is a kernel into a free target and \(U_O/C'\) is torsion-free. Throughout, a bar on \(C'\) or \(G'\) denotes base change of these actual modules, not a kernel recomputed at \(s=0\).

In the active-Clifford Morita multiplicity the actual primitive odd-\(N\) scalar source is
\[
c(s)=u_{13}+s u_{11}+s^2u_9+s^3u_7+s^4u_5+s^5u_3 .
\]
It belongs to both sign branches. The [archived endpoint](constrained-construction-scalar14-image-generator-result-20260913.md) gives \(m(s)=s^3 c(s)\); in particular \(F(c)=s^8 c=s^5m\). The source reduces to the nonzero \(u_{13}\). But the intrinsic image class \([s^5m]\) maps to zero under \(I'/sI'\to U_O/sU_O\). Every regular readout through the ambient inclusion of **the image** therefore misses this class. These assertions use the displayed polynomial sum, not division of a measured null image by \(s^8\).

## One readout on representatives

Use the fixed split active Clifford frame \(U_O=S_O\otimes K\), where \(K\) is the Morita space. On \(K\), let \(P_{\rm inv}\) be the projector onto its complete transverse Spin(9)-invariant summand (zero on the other isotypics), and \(P_{13}\) its radical PBW degree-13 projector. Let \(\lambda_{12}\) be the zero-based coordinate 12 in the archive's 14-dimensional invariant basis. In the [endpoint receipt](../results/constrained_construction_scalar14_image_generator_v1/normal.json) this coordinate of \(u_{13}\) is \(18/64=9/32\). A normalized regular row and its active extension are
\[
d=\tfrac{32}{9}\lambda_{12} P_{13}P_{\rm inv},\qquad
L_O=1_{S_O}\otimes d:\ C'_O\longrightarrow S_O .
\]
This can equivalently be evaluated by extracting each Morita coefficient with an active matrix unit and applying the same row to that coefficient. It uses no inverse normal parameter. The row is chosen in the fixed split frame; no charge compatibility with a physical target off the null cone is claimed.

To check gauge descent over \(O\), project a Morita coefficient of \(g\in G'_O\) to its invariant odd-\(N\) summand before taking degree 13. That projection belongs to the actual source: \(B^2\) preserves \(N\) parity and the old constraints vanish on the complete scalar isotypic. This summand of \(C'_O\) is exactly \(O c(s)\). If the component is \(a c(s)\), its \(F\)-image is \(a s^8 c(s)\). It must be zero because \(F\) commutes with the active matrix units, transverse invariants and radical parity. Freeness gives \(a=0\). Thus \(L_O G'_O=0\) before reduction, and \(d(c)=1\) because \(P_{13}c=u_{13}\).

On the null fibre, \(\bar L\) sends the class lifted by \(c\) to the physical module with unit normalization. It is the pullback of the intrinsic head functional through \(\bar F:\bar C'\twoheadrightarrow I'/sI'\), where the target of this arrow is the intrinsic fibre, **not** the ambient pointwise image. The predecessor calculation made both incoming odd-16 rows and the corrected incoming vector-9 row divisible by \(s\) on the intrinsic image lattice. Consequently \(\bar L\) intertwines all null supercharges and the connected null stabilizer, including null rotations. The raw rotations have the same action after the inner radical correction is killed.

## Covariance and exact boundary

In the complex Fourier convention, the nonzero null cone is the homogeneous orbit of a split null vector under \(\operatorname{Spin}(11,\mathbb C)\). Its vector stabilizer is the connected group with transverse \(\operatorname{Spin}(9,\mathbb C)\) and nine-dimensional null-rotation subgroup. The fixed-frame calculation can be made at that vector: the map \((g,s)\mapsto g(k+(s/2)n)\) is smooth at the basepoint since the orbit derivatives are tangent to the cone and the normal derivative has \(d(p^2)/ds=1\). Flat pullback preserves the actual polynomial kernels and images there. In the transported basis the pulled-back operators depend only on \(s\). The stabilizer intertwiner then defines a regular equivariant morphism on the punctured null orbit by transport, independent of \(g\) modulo the stabilizer.

The [ordinary Euler solution quotient](physical-fk-full32-old-equation-complex-boundary-20261130.md) carries the same active \(44+84\mid128\) simple, with radical charges and null rotations acting trivially. Fix an active identification at the reference null vector and transport it. Composing \(\bar L\) with this identification gives a readout into old solution classes, or into old on-shell curvatures after the ordinary curvature map. This is on the specialization of the polynomial source and kills its actual specialized gauge. It does not require the literal old charges to close on off-shell fields.

There is **no** null-equivariant extension to the full ordinary scalar \(U_O/sU_O\). The regular null Clifford module is generated by its Spin(9)-invariant unit, and the physical target has no Spin(9)-invariant vector. Any charge and Spin(9) equivariant map from the entire raw source is therefore zero. The coordinate formula in a chart can be evaluated on raw vectors as a linear row, but it loses that equivariance off the constrained source. If gauge is instead recomputed pointwise as \(\ker\bar F_{\rm raw}\cap\ker\bar C_{\rm raw}'\), it includes \(c(0)\), since \(F(c)=s^8c\): that other gauge quotient cannot detect this lift.

## Why this readout cannot detect a physical Euler submodule

Put \(E=I'_O\simeq C'_O/G'_O\) and write \(Q_n\) for a fixed odd charge in the normal block with \(Q_n^2=s b\,1_E\), \(b\in O^\times\). Its reduction is one of the radical charges. Then
\[
\ker(\bar Q_n:E/sE\to E/sE)=\operatorname{im}(\bar Q_n:E/sE\to E/sE).
\]
The inclusion from image to kernel follows from \(\bar Q_n^2=0\). Conversely, if \(\bar x\) is in the kernel, lift it to \(x\in E\) and write \(Q_n x=s y\) with \(y\in E\). Applying \(Q_n\) gives \(s b x=s Q_n y\). Freeness of \(E\) permits cancellation inside this identity, giving \(\bar x=\bar b^{-1}\bar Q_n\bar y\). No inverse \(s\) enters the readout.

The target \(44+84\mid128\) has zero radical action. Since the head map intertwines on **all** of \(E/sE\), it kills \(\operatorname{im}\bar Q_n\) and hence \(\ker\bar Q_n\). In particular it kills every radical-trivial submodule of the intrinsic fibre, including any putative Euler kernel consisting of one physical simple. Its unit evaluation on the class of \(c(0)\) proves that this class is not killed by \(\bar Q_n\). Thus the nonzero head is a quotient witness, not a representative of a propagating physical submodule.

This rules out using the displayed whole-fibre readout to detect such a kernel. It does not rule out a kinetic or a readout defined and required to intertwine only on its actual solution space: an ambient preimage under \(\bar Q_n\) need not lie in a proposed Euler kernel. Such a comparison first needs a specified kinetic and its intrinsic solution space. The result also does not give a through-origin polynomial map to raw component fields, or a wave residue. No new scan or GPU run was needed.
