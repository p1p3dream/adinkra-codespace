# A literal origin survivor on a nonuniform momentum quotient

19 November 2026. The corrected 77-column line has a **nonzero four-form field** on an explicit length-24 quotient of the original momentum ring. With the canonical metric compensation it satisfies the three ordinary Euler equations, the unchanged curvature descendant, and the two uncurled relations in the actual ordinary gauge images. In fact the full pure top exterior four-form image on this quotient has **dimension 120**. These are origin-supported fields, not propagating light-cone polarizations or nonzero off-shell operator solutions.

## The finite base and its actual gradients

Use the pinned B5 momentum coordinates, \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), and \(n=(1,1,0,\ldots,0)\), with \(q(n)=1\) for \(q=p^2\). Define a functional on homogeneous cubics by
\[
\ell(g)=g(n)+\sum_{j=0}^{9}[p_j^3]g+[p_0^2p_{10}]g.
\]
The two coefficient terms vanish on \(qS_1\): in this chart
\[
q=p_0p_1-p_2p_3+p_4p_5-p_6p_7+p_8p_9-p_{10}^2/4.
\]
Thus \(\ell(q l)=l(n)\) for every linear form \(l\).

Take the homogeneous central quotient \(T=S/I\), with \(I_3=\ker\ell\), \(I_2=\{v:\ell(p_i v)=0\text{ for all }i\}\), \(I_d=S_d\) for \(d\ge4\), and no degree-zero or degree-one relations. These spaces form an ideal. The coefficient map \(S_2\to\mathbf Q(i)^{11}\), \(v\mapsto(\ell(p_i v))_i\), has a nonzero minor **\(-2\)** on the columns \(p_0^2,\ldots,p_9^2,p_0p_{10}\). Accordingly \(T\) has Hilbert function \((1,11,11,1)\). Write \(u=[p_2^3]\) for its nonzero cubic generator. The explicit eleven dual quadrics \(v_j\) have \(p_i v_j=\delta_{ij}u\).

This identity is the reason the uncurled equations differ from those on a uniform jet. Every vector with entries in \(u\mathcal A_T\) is an actual ordinary gradient \(p\epsilon\), coefficient by coefficient in the PBW basis. Every symmetric tensor \(S_{ab}\) with such entries is an actual metric gradient: choose \(\xi_b\) so that \(p_a\xi_b=S_{ab}/2\). The analogous exterior gradient exists for every three-form with socle entries, using \(\sum_i e^i\wedge\iota_i=3\) on three-forms and the same dual quadrics. These are identities in the stated gauge **images**, not tests that replace those images with curvature kernels.

## The actual corrected field survives every stated equation

Use the [authenticated literal source](physical-fk-corrected-line-origin-flux-20261119.md#an-unsaturated-origin-witness-from-the-actual-candidate): the corrected frame \(8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18}\) with its canonical metric compensation, applied to source spinor coordinate zero at exterior mask `0xff8081fc` of degree 17. Its partner in the leading four-form row has the complementary exterior mask. Only their uncontracted product reaches the exterior volume at momentum degree three, since any contraction adds a momentum and dies in \(T\).

Let \(g\) denote that cubic coefficient of the actual field. The source operator's four-form is globally divisible by \(q\), so \(g\in qS_1\). Consequently \([g]=g(n)u\) in \(T\). The unsketched literal 4090 witness established \(g(n)\ne0\), with residue \((199296,0)\) at each of the three pinned primes in the published normalization. No specialization along the line \(p=tn\) is used to assert the uncurled identities on \(T\); its evaluation is used only to compute this surviving cubic coefficient.

The applied gravitino potential starts in momentum degree three, its curl in degree four, and the compensated metric is an actual gradient. The nonzero four-form is \(u\) times the top exterior word. Thus \(R_\psi=\mathsf R=0\), every momentum kills \(G_4\), and every charge kills \(G_4\): exterior insertion on the top word vanishes, while contraction adds another momentum. All ordinary Euler equations and the unchanged curvature descendant follow.

For the uncurled metric equation, the derivative of the metric gradient is a gradient and its spinor term is in the cubic socle, which the dual quadrics lift to the actual symmetric gradient image. For the uncurled reverse equation, the metric connection of a gradient is itself a spinor gradient. The remaining derivative of \(\psi\) and the flux term are both in the socle, hence in the actual spinor gradient image. The argument also works if the uncurled four-form descendant is required at the three-form potential level modulo its exterior gauge: both \(\nabla A_3\) and \(W^2\psi\) start in degree three. All lifts can be chosen simultaneously for the 32 charges. No ordinary gauge transformation can remove the nonzero literal \(G_4\), since \(p\wedge p\wedge=0\) still holds.

## Exact size of the pure top exterior flux image

Allow any exterior-degree-17 spinor input, still at momentum degree zero. These inputs have the same weight bounds and hence all pass the preceding equations after the same canonical compensation. Their four-form output is precisely the leading cubic operator evaluated at \(n\), times \(u\) and the exterior volume: each cubic coefficient belongs to \(qS_1\), where \(\ell\) is evaluation at \(n\). This leading map is equivariant under the nonnull stabilizer of \(n\), even though the entire quotient \(T\) need not be. Its output by ordinary closure lies in \(n\wedge\Lambda^3(n^\perp)\), of dimension 120. The exterior volume is invariant under the connected stabilizer. The even diagonal sign changes on the ten-dimensional complement separate its 120 coordinate triples, and proper signed permutations act transitively. A nonzero invariant subspace therefore contains all 120 directions. The verified coefficient supplies a nonzero direction, proving the exact dimension of this pure socle output image. This does not classify other exterior degrees.

The [exact replay](../results/fk_eq40_20261031/physical-fk-corrected-line-nonuniform-origin-survivor-20261119/sealed.json) binds the literal field residues, verifies the cubic functional, the dual quadric identities and the gauge lifts, and checks the transverse orbit. The example does not contradict the zero result on uniform jets, the polynomial no-go, or the zero result after exact \(q=0\) base change: this nonuniform ring has nonzero \(q\), even though its surviving curvatures are killed by \(q\). It also does not supply the missing frozen independent matter gauge arrows.

The [complete image calculation](physical-fk-corrected-line-nonuniform-origin-full-image-20261119.md) shows that these 120 already exhaust the curvature image on this base: the uncurled metric equation forces the entire gravitino potential to be an actual gradient. With the uncurled three-form relation, the ordinary potential image modulo actual target gauges has dimension 156, including 36 curvature-flat classes.
