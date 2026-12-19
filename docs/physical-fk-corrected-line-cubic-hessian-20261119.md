# Two further restrictions on the exceptional cubic gravitino

19 November 2026. The possible extra gravitino curl at nonzero null trace is restricted to cubics whose Hessian determinant vanishes on the **entire null quadric**. It also requires at least **three independent central coefficient directions** in the non-gradient part of the uncurled metric parameter. The first condition is necessary, not sufficient: two exact null-trace cubic controls with identically singular Hessians still have only the known **120 pure four-form curvatures**.

## The Hessian criterion is an identity, not a rank extrapolation

Use the length-24 cubic base of the [trace reduction](physical-fk-corrected-line-cubic-trace-20261119.md) and take the degree-two part of the first uncurled relation. Let \(x\) be an independent commuting vector of eleven variables, \(C(x)_{kj}=\sum_a c_{kaj}x_a\), and \(\Gamma(x)=\sum_a x_a\Gamma_a\) with \(\Gamma(x)^2=q(x)I\). Contract the two symmetric vector slots with \(x\) and divide the common factor two. In each PBW coefficient the literal equation is
\[
 C(x)Y(x)=\Gamma(x)\psi(x).
\]
Here \(Y_j(x)=\sum_b x_b Y_{jb}\), and \(\psi_k(x)=\sum_b x_b\psi_b^k\). The central Hessian matrix \(C(x)\) commutes with the Clifford matrix, which acts in the separate spin factor. Thus
\[
 C(x)\Gamma(x)Y(x)=q(x)\psi(x).
\]

The polynomial \(q(x)\) is irreducible in eleven variables. If \(\det C(x)\) is nonzero modulo \(q(x)\), the Hessian is invertible over the fraction field of the null-quadric coordinate ring. Consequently every coefficient of \(\Gamma(x)Y(x)\) is divisible by \(q(x)\). Since it is homogeneous of degree two, \(\Gamma(x)Y(x)=q(x)\epsilon\) for a constant tuple of spinors. Multiplying by \(\Gamma(x)\) and cancelling in the **free polynomial ring**, not the cubic quotient, gives \(Y(x)=\Gamma(x)\epsilon\). The original equation then gives \(\psi(x)=C(x)\epsilon\), precisely the degree-two actual gradient \(p\epsilon\) on the cubic base. The other degrees are handled by the free lower polynomial relation and the perfect cubic pairing as before. So the gravitino is an actual gradient on every cubic with a Hessian invertible at some complex null direction. The full coupled curvature image at nonzero trace on that class is exactly 120, by the existing degree-17 source construction. The criterion alone does not give the number of curvature-flat three-form potential classes.

## A non-gradient parameter cannot use only one or two central directions

Subtract the momentum-space gradient parameters \(Y_j(x)=\Gamma(x)\epsilon_j\), which do not change \([\Gamma(x)Y(x)]\) modulo \(q(x)\). Let \(U\) be the span in the central index of the remaining spinor-valued linear coefficients. If \(\dim U=1\), the nonzero catalecticant guarantees that \(C(x)|_U\) is not the zero linear map and hence is injective at the generic null point.

For \(\dim U=2\), if all the two-column minors vanish modulo \(q(x)\), each is zero already as a polynomial. In fact a two-by-two determinant depends on at most four linear forms, whereas a nonzero scalar multiple of \(q(x)\), of the same degree, has rank eleven. The two Hessian columns would then be pointwise dependent for all \(x\). To rule that out, change basis in \(U\) so at one \(x_0\) the first column is \(a\ne0\) and the second vanishes. In the first-order expansion about \(x_0\), pointwise dependence forces the image of the second column's linear map into \(\langle a\rangle\). By catalecticant injectivity that map is not zero. On the dense set where it is nonzero the first column lies in the same line, so its image is likewise contained in \(\langle a\rangle\). Both linear maps are symmetric matrices because \(c\) is symmetric. Two symmetric matrices with image in the same line are proportional, contradicting catalecticant injectivity on \(U\).

Thus the Hessian restriction to \(U\) is injective at the generic null point for either dimension one or two. The same cancellation makes the parameter and gravitino gradients. Any actual nonzero Rarita output must therefore have at least one PBW coefficient with three or more independent central directions, even after subtracting the literal gradient pairs.

## A three-direction defect forces an independent low-rank Hessian slice

Suppose the non-gradient coefficient uses exactly three central directions. If the Hessian restriction to those columns drops rank everywhere on the null quadric, each three-by-three minor is divisible by \(q\). Every such determinant depends on at most nine linear forms. A nonzero polynomial in nine independent linear forms cannot have \(q\) as a factor: complete those forms to a basis and take the degree in each missing variable, which adds under products. Since the rank-eleven \(q\) depends on at least one missing variable, all the minors must already vanish in the full polynomial ring.

Now take a point where the three restricted columns have maximal rank \(r\le2\), and choose a nonzero vector \(v\) in their point kernel. The first variation of the \((r+1)\)-column wedge at that point, with \(v\) last, forces the image of \(x\mapsto C(x)v\) into the fixed \(r\)-dimensional column image at the point. Symmetry in the two slots of \(c\) identifies this linear map with the Hessian slice \(C(v)\). It has rank at most two. Thus a cubic with no nonzero Hessian slice of rank at most two also rules out every three-direction parameter defect. The same argument does not rule out a larger central span.

## Exact controls on the rank-drop locus of the Hessian

The [checked fixtures](../results/fk_eq40_20261031/physical-fk-corrected-line-cubic-hessian-20261119/sealed.json) have full catalecticant rank **11**, nonzero null traces, and Hessian nullity at least **three for every** direction. In the first Perazzo-type example a fixed seven-dimensional subspace maps into only four rows for every Hessian. In the second, six fixed directions map into only three rows. This verifies singularity identically, not by sampling the null quadric.

Both literal uncurled metric matrices independently reach rank **7,392** on the 4090 over \(\mathbb F_{257}\). The 352 independent literal gradient pairs give the matching characteristic-zero upper bound and are replayed when generating the byte-identical inputs. The complete gravitino potential is consequently gauge in both examples. With the unchanged descendant, the actual full curvature image is the 120 top four-form directions. These are points on the singular-Hessian locus outside any possible Rarita-exceptional set; the tests do not classify its components. This does not prove that the remaining exceptional set is empty, or construct the frozen off-shell source gauge map.

The [split-cubic family theorem](physical-fk-corrected-line-perazzo-family-20261119.md) now proves this no-Rarita conclusion without a numerical genericity assumption for every full-catalecticant Perazzo split with full-column cross block. It includes identically singular Hessians at null trace and gives the exact 120-dimensional four-form image when the trace is nonzero.

The [corank-one Euler theorem](physical-fk-corrected-line-cubic-corank-one-20261119.md) and [quadratic syzygy criterion](physical-fk-corrected-line-cubic-syzygies-20261119.md) give independent exclusions. The latter proves that a remaining Rarita exception needs at least seven minimal quadratic syzygies with linear relations and no linear syzygy of the null Hessian itself.
