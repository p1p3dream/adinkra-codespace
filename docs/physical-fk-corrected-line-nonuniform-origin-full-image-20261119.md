# Complete ordinary image on the explicit nonuniform origin base

19 November 2026. On the [length-24 momentum quotient](physical-fk-corrected-line-nonuniform-origin-survivor-20261119.md), the corrected 77-column line has **exactly 120 ordinary curvature directions** in the full coupled field test. There are no additional Rarita or metric curvatures. If the uncurled three-form equation modulo its actual gauge is imposed as well, the complete image of the ordinary potential classes has dimension **156**: the 120 detected by curvature and **36 nonzero curvature-flat three-form classes**. This is an image calculation on the specified central quotient, not a count of propagating modes or of unrestricted off-shell fields.

## The uncurled metric equation forces an actual spinor gradient

Let \(u\) be the cubic socle generator and let \(v_k\) be the dual quadrics with \(p_a v_k=\delta_{ak}u\). Then
\[
p_a p_j=\sum_k c_{kaj}v_k,\qquad c_{kaj}=\ell(p_kp_ap_j).
\]
The cubic tensor has independent blocks \(\{0,1,10\}\) and the eight singletons \(\{2\},\ldots,\{9\}\): a nonzero \(c_{kaj}\) has all three indices in the same block. This is an exact consequence of the chosen cubic functional.

Since the corrected metric is an actual gradient, the uncurled metric equation, after removing its invertible charge pairing, says \(\Gamma\odot\psi=p\odot Y\). Consider momentum degree two and write the coefficients as \(\psi_2=\sum_k v_k\psi^{(k)}\) and \(Y_1=\sum_j p_jY^{(j)}\). For \(k\) in a block \(J\), the right-hand side in the coefficient of \(v_k\) is supported in at least one vector slot on the span of the covectors of \(J\). Taking both vector arguments equal to an anisotropic vector in their annihilator gives \(2\Gamma(x)\psi^{(k)}(x)=0\). The annihilator has dimension at least eight, larger than the maximal totally isotropic dimension five, so anisotropic vectors span it. Hence \(\psi^{(k)}\) vanishes on that annihilator.

Now fix one anisotropic \(x_J\) there and use it in just one vector slot. For any vector \(y\), the equation gives
\[
\psi^{(k)}(y)=\sum_{a,j\in J}c_{kaj}\,e^a(y)\,\Gamma(x_J)^{-1}Y^{(j)}(x_J), \qquad k\in J.
\]
This is the coefficient of an actual gradient, with linear spinor parameter formed by summing \(p_j\Gamma(x_J)^{-1}Y^{(j)}(x_J)\) over all blocks and their indices. Thus the whole quadratic gravitino is gauge, not just curvature-flat. This proof does not require making a null B5 coordinate gamma matrix invertible; it uses anisotropic vectors in the annihilator.

The constant part of \(\psi\) is zero by the same diagonal argument with zero right-hand side. Degree one has no relations introduced by the central quotient, and the polynomial degree-one metric identity implies a spinor gradient: at every nonzero momentum the same transverse argument confines \(\psi\) to its momentum direction, and the ordinary polynomial Koszul identity gives the constant parameter. The cubic part is a gradient by the dual quadric construction. Hence the full \(\psi\) is gauge on this base. The argument applies coefficientwise in the Weyl PBW basis, without using the Euler equations.

## The 120 four-form directions exhaust the curvature image

The unchanged curvature descendant now has \(D_\alpha G_4=0\) for every charge. The frame operator starts in momentum degree two. Its canonical compensating scale cannot have a lower band either: a corresponding degree of its uncorrected metric is zero, and in the polynomial gradient-plus-conformal decomposition a conformal term cannot be a gradient, as seen on a transverse anisotropic diagonal. Thus the three-form potential starts in degree two and \(G_4\) is all in the cubic socle. There all charge operators on coefficient words act by exterior insertion, since any contraction adds a momentum and vanishes. Their common annihilator is exactly the exterior volume. Thus no other exterior component of the four-form can survive, and \(\mathsf R=R_\psi=0\). The [original nonuniform witness and orbit proof](physical-fk-corrected-line-nonuniform-origin-survivor-20261119.md#exact-size-of-the-pure-top-exterior-flux-image) already give rank 120 in that top component. This proves the full curvature-image statement on this base, requiring only the two uncurled relations and the unchanged curvature descendant together with the ordinary Euler equations.

## Three-form potential image with the uncurled three-form equation

There are additional target potential classes unseen by curvature. Over the untruncated polynomial ring, keep the quadratic momentum band \(A^{(2)}_3\) of the actual corrected extraction. Its curl is the cubic band, which is divisible by \(q\). Coefficientwise in the exterior-degree-15 source symbol, the ordinary polynomial Koszul identity gives
\[
G_4^{(3)}=q\,p\wedge B_0,\qquad A_3^{(2)}=qB_0+p\wedge C_1.
\]
Here \(B_0\) has no momentum factors and \(C_1\) has one. To see both steps without denominators in momentum, first divide the already divisible cubic by \(q\) and use closure; for a closed term of momentum degree \(d\) and form degree \(k\), the contraction homotopy \(H=\sum_i\partial_{p_i}\iota_i\) satisfies \(p\wedge H+H p\wedge=(11-k+d)I\). Take \(d=1,k=4\), then \(d=2,k=3\) for the difference. The momentum-independent \(B_0\) is unique, since no nonzero constant form is killed by exterior multiplication by all momenta. It is therefore Lorentz covariant. On exterior-degree-17 spinor inputs its exterior-volume image in \(\Lambda^3 V^*\) is nonzero by the literal curvature witness. The even sign changes and proper signed permutations in the full orthogonal group separate and connect all 165 coordinate triples. Hence its exterior-volume image has rank 165 before taking the ordinary gauge quotient.

When the uncurled three-form equation is imposed, the already proved pure gauge \(\psi\) implies \(D_\alpha[A_3]=0\) in the actual ordinary potential quotient. All cubic three-form terms are actual gauges on \(T\), so the only possible class comes from \(A_3^{(2)}\). Charge action on that quotient is exterior insertion, as the cubic contraction terms are gauges. Thus the possible classes are exactly the top exterior classes of \(q B_0\). The exterior-degree-17 inputs attain all of them and satisfy the other coupled equations by the earlier construction.

The [exact degree-two gauge replay](../results/fk_eq40_20261031/physical-fk-corrected-line-nonuniform-origin-full-image-20261119/sealed.json) builds the literal exterior gauge on 605 parameters and 1,815 target potential slots. It has rank **495**, and its composition with the standard four-form curl is zero. The full ambient potential quotient in this grade has dimension 1,320; the corrected line occupies only the image of \(q\Lambda^3V^*\). In that image the actual target gauge kills exactly nine of the 165 possible constant forms multiplied by \(q\). They are \(q(e^0+e^1)\wedge e^1\wedge e^j\) with \(2\le j\le10\); their actual gauge parameters are \(p_1e^1\wedge e^j\), using \(q=p_0p_1\) in degree two of this quotient. The remaining image has exact rank **156**, and its curvature-flat subspace has exact rank **36**, represented by \(q(e^0+e^1)\wedge e^a\wedge e^b\) with \(2\le a<b\le10\). These flat classes are not ordinary gradients, even though their four-form curvatures vanish.

This classification uses the full ordinary **target** gauge image on this Artinian base. It does not assert that the independent ordinary matter gauges lift to the frozen source or that these 36 flat classes are present on the smooth cone.

The [generic cubic continuation](physical-fk-corrected-line-generic-cubic-origin-20261119.md) proves the same exact 120-dimensional four-form curvature image on a nonempty open set of length-24 cubic quotients. On that open set the potential image has dimension 165 rather than 156, so it has 45 curvature-flat non-gauge classes.
