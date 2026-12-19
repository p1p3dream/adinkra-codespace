# Working backward from the physical pure-spinor 84

1 December 2026. Same geometric three-form assignment and weight-13 comparison as Gate 1. This identifies the exact target character and tests one archived alternative with its actual gauge. It neither proposes a new source nor opens a new derivative-weight search.

## Reference character and non-exactness

Use the [finite polynomial Koszul comparison](adynkra-11d-finite-koszul-comparison-20260913.md) from the ordinary component gauge-and-equation complex to the minimal pure-spinor complex. In its notation \(\Phi=\epsilon\sum_{j=0}^{32}(-hV)^j i\). The two finite perturbation contractions give the comparison on cohomology and are polynomial over the momentum ring, so the comparison remains a quasi-isomorphism at the fixed nonzero null momentum \(k\). A transverse physical three-form in the ordinary Euler kernel modulo its actual gauge has a nonzero class in \(H^3(k)\). This supplies non-exactness; having a \(\lambda^3\theta^3\) term alone would not prove it. The [ordinary component baseline](physical-fk-full32-old-equation-complex-boundary-20261130.md) and [pure-spinor reference](https://arxiv.org/pdf/1001.0112) specify the physical sector. The [archive's bosonic comparison](adynkra-11d-first-momentum-bosonic-source-circuit-20260913.md) gives the leading \(\lambda^3\theta^3\) and next \(p\lambda^3\theta^5\) terms with typed component input.

Here is the exact grading of the full comparison, not an extrapolation from the first two terms. Keep \(\deg\theta=-1,\deg p=2,\deg\lambda=0\) with pure-spinor degree separate. In the [curved component ordering](adynkra-11d-component-curved-lift-proof-20260912.md) assign each \(F_i\) generator degree \(-i\), so \(F_0\) has degree zero. The constant curved arrows lower \(F\)-index by one, the degree-one momentum arrows raise it by one, and the degree-two momentum bosonic Euler arrow raises it by three. Their net degree is \(+1\) in all three cases. The \(p\lambda\theta\) perturbation term also has degree \(+1\); the homotopy \(h\) replaces one \(\lambda\) with one \(\theta\), so it has degree \(-1\). Thus the inclusion \(\Phi\) is homogeneous, with no change of degree when projecting onto \(F_0\). It is Lorentz covariant: the curved arrows are typed momentum tensors and \(h,i,\epsilon\) use the invariant contractions and scalar projection.

The ordinary transverse three-form lies in the \(F_3\) bosons and has longitudinal boost weight zero on \(A_{ijk}\) with all three indices transverse. Its representative therefore has the exact combined boost/grading character **\(h=-3\)**. Equivalently, in every term at momentum degree \(m\) its \(\theta\)-degree is \(3+2m\); the Lorentz-covariant evaluated coefficient on the transverse tensor compensates the longitudinal rescaling of \(k^{\odot m}\), and the combined character is \(-3\). This argument uses a class of the reference complex, not the quartic head functional or a selected pure-spinor point.

For a homogeneous comparison of character \(13\), the required source character is \(h-13=-16\). In the ordinary scalar grading, weight \(2N-32\) then requires **radical PBW degree \(N=8\)** in the actual specialized gauge quotient. A matching transverse \(84\) at that degree would be only a necessary condition.

## One existing alternative: the two-constraint scalar before adding the quartic

Use \(C_\sigma=\ker(M_\sigma,N_{\rm old})\subset U\) from the [smaller scalar lift](adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md), with the actual declared gauge \(G_\sigma=\ker(F|_{C_\sigma})\). This source was independently motivated by the regular smaller graviton lift and has an [archived physical socle in its intrinsic image](constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md). Its specialized gauge quotient is the intrinsic fibre of \(I_\sigma=F(C_\sigma)\), not the ambient image of \(\bar F\). Both choices of the archived source sign are tested by the same argument.

Write \(I=F(U)\) in the split normal model \(p(s)=k+(s/2)n\). The scale action fixes \(k\) and gives \(s\) weight \(4\). Polynomial normal calculations here are on the actual source and image: near the null point, the smoothly parametrized orbit times this slice gives flat pullback of the kernels and images, as in the [source readout analysis](scalar-superfield-quartic-source-null-readout-20261201.md).

First \(I\) is generated from raw source degrees \(N\le3\). Indeed, at \(s=1\), all the \(\lvert B\rvert=6\) sectors are in auxiliary spins \(j=6,7,8\). The same [two endpoint coefficient calculation](scalar-superfield-quartic-pure-spinor-gate1-20261201.md), reflected to the low end, gives nonzero projections onto their charge-six lines from \(N=8-j\) and \(9-j\), one for each parity. In the standard \(\operatorname{Sym}^{2j}\) realization the two axes have orthogonal weight bases, so the nonzero lowest and next-lowest coefficients also give nonzero rank-one projections *from* the two end lines. The support projector acts separately in each spin and parity string; \(F(1)\) need not preserve the auxiliary spin. For a constant source \(v\) of degree \(N=n\), replace its charge-six projection at \(s=1\) by a sum of projections of low-degree vectors \(v_d\) in the same respective parity, with \(d\le n\). Then the pinned scaling \(F(s)=t^{16}t^{-N}F(1)t^N\), \(t^2=s\), gives the exact integral identity
\[
 F(s)v=\sum_d s^{(n-d)/2}F(s)v_d .
\]
Every exponent is nonnegative and integral. The operator \(F\) has combined weight \(32\), so \(I\) has homogeneous generator weights at most \(6\) in its image grading.

The [old source operators](constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md) are supported on the unit nonnull charge pairs \(\pm8\) and \(\pm3\), respectively, and their homogeneous polynomial identities extend from nonnull momentum. Thus the charge cutoff
\[
 L=(B^2-9s)(B^2-64s)
\]
maps the raw \(U\) into the actual \(C_\sigma\), since it kills both excluded pairs. The charge-six support of \(F\) gives \(F L=-756s^2 F\). It follows that
\[
 s^2 I\ \subset I_\sigma\ \subset I .
\]
Every homogeneous element of image weight \(16\) in \(I_\sigma\) lies in \(s^3 I\): the generator weights of \(I\) are at most \(6\), and each power of \(s\) adds \(4\). Hence it lies in \(s I_\sigma\). The claim can be read in the graded polynomial normal model before localizing; it then gives the intrinsic null fibre criterion. Since the identification by \(F\) adds \(32\), the actual specialized gauge quotient has **no source weight \(-16\)**, even before projection to transverse type \(84\). The required \(N=8\) does not survive the declared gauge of this alternative. Checking a raw \(N=8\) representation inventory instead would miss this failure.

No other source was tested. The result is a weight veto for the stated physical assignment and this one archived gauge quotient. It does not exclude changing the source or its gauge, and says nothing about a kinetic or propagation of an ordinary scalar carrier.
