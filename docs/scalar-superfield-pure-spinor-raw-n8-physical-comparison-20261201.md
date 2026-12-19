# Physical comparison of the raw N=8 top-slot pencil

1 December 2026. Continuation of the [expanded pencil](scalar-superfield-pure-spinor-raw-n8-expanded-pencil-20261201.md) and [exact generic closure](scalar-superfield-pure-spinor-raw-n8-generic-closure-20261201.md). The generic completed field is nonzero but exact. The remaining two exceptional kernels contain no further closed direction. Thus the stated eleven \(m=3\) and two \(m=4\) symbols, with a single common input in the two specified \(N=8\) singlets, do not produce the physical class.

## Actual polynomial gauge image

The [orbit argument](scalar-superfield-pure-spinor-raw-n8-generic-closure-20261201.md) makes evaluation at \(\lambda_*\) injective on each transverse-equivariant homogeneous polynomial block, but the stabilizer conditions alone need not characterize its image. At degree two the stabilizer equations have exact kernel dimensions \(31,21,5\), larger than the [polynomial dimensions](scalar-superfield-pure-spinor-raw-n8-counts-20261201.md) \(6,8,2\). Substituting the larger spaces into \(d_2\) could falsely declare a class exact.

To recover the actual evaluation image, let \(L\) be a transverse root generator on the two input spinor halves, with \(L^2=0\) in the 16-dimensional spinor. Then
\[
e^{sL}\lambda_*=\lambda_*+sL\lambda_*.
\]
For a polynomial of bidegree \((2-b,b)\) restricted to this line, the degree is at most
\[
j=(2-b)\mathbf 1_{L\lambda_{*,A}\ne0}+b\mathbf 1_{L\lambda_{*,R}\ne0}.
\]
Equivariance gives the necessary equation \(\rho(L)^{j+1} y=0\) on the value \(y\), where \(\rho\) is the infinitesimal Fock/exterior tensor action. Use the same Chevalley Lie basis as in the orbit certificate. The first 21 square-zero generators suffice: adjoining these exact rational equations to the stabilizer equations leaves dimensions \(6,8,2\). Since the actual polynomial evaluation is injective and its independently counted dimensions are \(6,8,2\), the solution spaces are exactly that image. No rational-orbit section is substituted for a polynomial gauge parameter.

Act on the resulting 16 gauge basis values by the pinned \(d_2=d_A+d_R\). The degree-three comparison uses 47 separating coordinates, found by the orbit/stabilizer procedure. In these coordinates the image has exact rank 12; adjoining the generic field leaves rank 12. The [actual image receipt](scalar-superfield-pure-spinor-raw-n8-actual-image-20261201.json) supplies the gauge evaluation basis and the coordinates of a primitive, supported in the \(b=0\) gauge block. Injectivity at degree three upgrades the equality of values to an equality in the polynomial pure-spinor quotient. The direct field contraction also reproduces zero on all 31 degree-four separating coordinates. Since the reference \(v_{\rm phys}\) is non-exact, this field is not a nonzero multiple of it modulo the actual \(d_2\).

## Exceptional ratios

Take the full rank-six necessary kernel at \(t=0\) over \(\mathbb Q\), and at the quartic roots over \(\mathbb Q[t]/(f)\), where \(f\) is the irreducible quartic from the pencil. In each case use the basis consisting of the generic direction and an exactly independent second direction. On both vectors, evaluate the same completed \(d_3\) coordinate: \(b=2\), active Fock mask 194, radical wedge \((1,\ldots,15)\), at \(\lambda_*\). The generic column vanishes. The second gives \(5232984064/529\) at \(t=0\); in the quartic number field it gives the nonzero cubic recorded in the [exceptional receipt](scalar-superfield-pure-spinor-raw-n8-exceptional-closure-20261201.json). Irreducibility makes this value nonzero at every conjugate root. Hence the exact restriction of \(d_3\) has rank one in each two-dimensional space. Its kernel is precisely the generic direction, including all possible cancellations, and that direction is already exact.

Together with the archived infinity and \(4:13\) checks and the three previously proved exact columns, this closes the stated common-input top-slot pencil. It does not constrain the lower symbol slots, different raw source charts, or more general constructions.

Replay the actual-image and exceptional steps from the repository root:

    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_actual_image.py
    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_exceptional_closure.py

Receipt SHA-256:

- Actual polynomial gauge image: 8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad
- Exceptional closure: 591f33c98b3524e6e46dda9fbdd1b81e53c69872258664e3fcace6008deee8bf
