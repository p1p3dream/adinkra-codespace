# Exact corrected-line field image on generic length-24 cubic origin quotients

19 November 2026. The nonzero ordinary four-form seen on the special nonuniform origin quotient persists on a **nonempty Zariski-open set** of graded cubic quotients with Hilbert function \((1,11,11,1)\). For the canonically gradient-compensated line of the corrected 77-column family, the full coupled ordinary curvature image is exactly **120-dimensional**, entirely in the four-form. With the uncurled three-form equation also imposed, the image modulo actual target gauge has **165 potential classes**: the 120 curvature directions and **45 curvature-flat classes that are not gauges**.

## The central algebra and its exact rank witness

Let \(c_{ijk}\) be a symmetric cubic tensor with full first catalecticant rank. Its dual graded algebra has basis \(1,p_i,v_k,u\), with the degree-two and degree-three products
\[
p_i p_j=\sum_k c_{kij}v_k,\qquad p_i v_j=\delta_{ij}u,
\qquad \mathfrak m^4=0.
\]
All higher products vanish, and symmetry of \(c\) makes the degree-three product associative. Write \(t_a=\sum_i\eta^{ii}c_{aii}\), so \(p_a q=t_a u\) for \(q=p^2\). The certified sample has \(t\ne0\).

The [exact rank receipt](../results/fk_eq40_20261031/physical-fk-corrected-line-generic-cubic-origin-20261119/sealed.json) binds a single integer cubic tensor and all five exact RTX 4090 replays. The uncurled metric system has 23,232 rows and 7,744 columns. Its rank is **7,392** modulo 257. The full 352-dimensional space of literal gradient pairs is independently checked over the integers, giving the matching upper bound over characteristic zero. The degree-two form-gauge rank is **594**, with 11 independent gauge-for-gauge columns checked exactly. Appending the 165 columns of \(q\Lambda^3 V^*\) raises the rank to **759**. A CPU FLINT replay matches both form ranks and the final curl rank; duplicating an independent \(qB\) column drops the GPU join rank to 758.

These are maximal ranks with the specified kernel and gauge-for-gauge identities. Their nonzero minors, nonzero trace covector, and full catalecticant rank define a nonempty Zariski-open condition on cubic tensors. The [replay archive](../results/fk_eq40_20261031/physical-fk-corrected-line-generic-cubic-origin-20261119/replay-inputs.tar.zst) includes the actual signed residue matrices and the explicit tensor.

## The first uncurled equation makes the gravitino pure gauge

The compensated metric is an actual gradient. At momentum degree two, write
\(\psi_b=\sum_k v_k\psi^k_b\) and \(Y_b=\sum_j p_jY_{jb}\).
The uncurled metric equation is then
\[
\Gamma_a\psi^k_b+\Gamma_b\psi^k_a
=\sum_j\big(c_{kaj}Y_{jb}+c_{kbj}Y_{ja}\big).
\]
The checked 352-dimensional kernel is exactly the gradient pairs
\((\psi,Y)=(p\epsilon,\Gamma\epsilon)\) for a degree-one spinor parameter. At momentum degrees zero and one the same statement follows from the polynomial uncurled metric identity, since there are no degree-one relations. At degree three every vector entry is already an actual gradient by \(p_i v_j=\delta_{ij}u\). Thus \(\psi\) is pure gauge in every degree and the Rarita curvature is zero, coefficient by coefficient in the PBW basis.

## Exact flux and potential images

The unchanged curvature descendant now gives \(D_\alpha G_4=0\) for all charges. The literal compensated four-form starts in momentum degree three, so over this algebra its coefficients are in the cubic socle. There the charges act by exterior insertion, confining \(G_4\) to the top exterior word. The [literal leading-band factorization](physical-fk-corrected-line-nonuniform-origin-full-image-20261119.md#three-form-potential-image-with-the-uncurled-three-form-equation) gives
\[
A_3^{(2)}=qB_0+p\wedge C_1,
\qquad G_4^{(3)}=q\,p\wedge B_0=u\,t\wedge B_0 .
\]
The actual corrected line was already verified to attain all 165 constant \(B_0\) values in exterior volume on exterior-degree-17 inputs. Such inputs have only cubic gravitino components, which are actual gradients here. Their flux term in the reverse uncurled equation is cubic and also lies in the gradient image. The ordinary Euler equations and the unchanged curvature descendant hold on these inputs. Thus every value of \(u,t\wedge B_0\) is attained by an actual solution, and its rank is exactly 120.

If the uncurled three-form law is imposed, the pure-gauge gravitino implies \(D_\alpha[A_3]=0\) in the ordinary potential quotient. All cubic three-form potentials are gauge by the same perfect degree-one/degree-two pairing. On the degree-two potential quotient, charges again act by exterior insertion, since the contraction term lands in cubic gauge. Thus the possible classes are precisely the top exterior \([qB_0]\) values, all attained by the same degree-17 inputs. The form join of rank 759 proves they are independent modulo the rank-594 actual gauge image. The curl has rank 120 on this 165-dimensional space, leaving exactly **45 curvature-flat non-gauge classes**.

The [earlier special cubic quotient](physical-fk-corrected-line-nonuniform-origin-full-image-20261119.md) has the same 120-dimensional curvature image but only 156 potential classes because nine \(qB_0\) directions lie in its quadratic gauge image. Neither calculation gives propagating smooth-null modes or an independent frozen off-shell \(K\). The curvature vanishes after exact mass-shell base change, since its literal operator is divisible by \(q\).

The [trace-covector continuation](physical-fk-corrected-line-cubic-trace-20261119.md) proves the same exact curvature rank on **every** full-catalecticant cubic with nonnull trace, without using the quadratic metric rank. It also bounds the remaining Rarita contribution for nonzero null trace and seals a diagonal null-trace cubic with exactly the same 120 curvature and 165 potential classes.
