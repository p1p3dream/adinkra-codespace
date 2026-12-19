# Gate 1: allowing the comparison to commute modulo pure-spinor gauge does not help

1 December 2026. This is a necessary fibre test at the same level-16 assignment. Keep the actual ordinary quartic source, its actual gauge, and its strict field charges. The comparison is now allowed to intertwine charges only after quotienting the target by exacts.

## Weights on the two fibres

At a split nonzero null vector \(k\), use the [combined boost and grading torus](scalar-superfield-quartic-pure-spinor-intrinsic-hom-20261201.md). The grading here is \(\deg D=1,\ \deg p=2,\ \deg\theta=-1,\ \deg\lambda=0\), keeping \(\lambda\)-degree separate as before. The longitudinal boost has \(k\) of weight \(+2\), and the combined action fixes \(k\). It gives each radical derivative a weight \(2\) and each active derivative weight \(0\). The scalar PBW cyclic seed is top \(\theta\), with weight \(-32\) because the spin determinant is trivial. Consequently the raw \(N\)-radical-degree component of \(U_k\) has weight \(2N-32\); equivalently each radical-dual \(\theta\) contributes \(-2\), while each active-dual \(\theta\) contributes zero.

For the actual source, the [charge-six endpoint calculation](scalar-superfield-quartic-pure-spinor-gate1-20261201.md) gives \(C'_k\subset J_{\rm rad}^{13}U_k\). Thus \(C'_k\) has weights contained in \(\{-6,-4,-2,0\}\). Its actual gauge image is torus-stable, as it is the specialization of homogeneous covariant polynomial gauge. Therefore the source quotient \(E_k=C'_k/\operatorname{im}(G'_k\to C'_k)\) has weights in the same set. No claim about the pointwise recomputed gauge or constraint kernel is used.

Each radical-dual \(\lambda\) has weight \(-1\), and each active-dual \(\lambda\) weight \(+1\). The pure-spinor ideal is stable under the torus. The raw degree-three target \(B^3_k=P_3\otimes U_k\) therefore has weights among \(2N-32+3-2b\), with \(0\le N\le16,\ 0\le b\le3\), hence maximum \(3\). The degree-three quotient and cohomology are
\[
 T=B^3_k/\operatorname{im}d_2(k),\qquad
 H^3=\ker(d_3(k):T\to B^4_k).
\]
The differential \(d=\lambda D\) has combined character \(+1\) in this grading: each radical term has \(2-1\), and each active term \(0+1\). Thus the exacts, quotient and closed classes are torus-stable. No coinduction claim is made for \(T\). Every transverse type of \(H^3\), including the physical three-form \(84\), has weight at most \(3\), without having to resolve the particular character of that \(84\).

## Disjoint characters give the veto

A parity-correct comparison of character \(13\) must send the weight-\(a\) subspace of \(E_k\) to the weight-\(a+13\) subspace of \(T\). Its only possible target weights are therefore \(7,9,11,13\), none present even in \(B^3_k\). In particular
\[
 \operatorname{Hom}(E_k,T)_{\text{torus character }13}=0.
\]
The veto holds before imposing the radical charge equations, transverse intertwiners, or null rotations, and without requiring the whole image to be closed. It excludes a nonzero \(84\) in the intersection of the image with \(H^3\), even for a comparison required to commute with charges only modulo target gauge.

Any polynomial homogeneous chain comparison with the same ordinary source and gauge inducing such a quotient map fails this necessary nonzero-null test. This does not assert anything about chain lifts for a changed source, engineering assignment, or target complex. No origin Ext computation, large solve, or GPU job was needed.
