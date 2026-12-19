# Gate 1 raw-scalar diagnostic: the \(N=8\) extraction block

1 December 2026. Raw ordinary \(U\) only, as a test of extraction, at the same level-16 assignment. No source or gauge proposal is made.

## Weight-only span passes at the fixed chart

At split nonzero null momentum \(k\), write \(\Sigma_D=A\oplus R\) for the active and radical label spaces. The left Clifford algebra is \(\operatorname{Cl}(A)\widehat\otimes\Lambda R\), with the left \(D\), graded right \(Q\) convention already fixed. Write \(P_{g,b}\) for pure-spinor degree \(g\) and radical-dual label count \(b\) (a boost eigenspace after quotienting the quadrics). The [physical \(84\)](scalar-superfield-pure-spinor-physical84-backward-gate-20261201.md) has combined character \(-3\); a character-13 map must start in \(U_8=\operatorname{Cl}(A)\widehat\otimes\Lambda^8R\) in regular PBW coordinates. The entire degree-three target at character \(-3\) is
\[
 Y_3=\bigoplus_{b=0}^3 P_{3,b}\otimes\operatorname{Cl}(A)\otimes\Lambda^{13+b}R.
\]
The closed reference class to test can be taken to be the \(\Phi(A_{123})\) of the [finite comparison](adynkra-11d-finite-koszul-comparison-20260913.md) on one nonzero transverse three-form. Its [leading term](adynkra-11d-threeform-source-representative-20260913.md) is \(-v^1v^2v^3\), and the full finite comparison ensures closure and non-exactness, not the leading term alone.

If one temporarily ignores transverse and null-rotation covariance of the operator, left multiplication of allowed boost weight spans **all \(Y_3\)** on \(U_8\). Indeed each \((13+b)\)-fold radical wedge factors as an \((b+5)\)-fold wedge times an eight-fold wedge. To fit the engineering bidegrees, take \(a=0\) for \(b\) even and \(a=1\) for \(b\) odd, and \(m=(8-b-a)/2\); the coefficient then uses \(b+5\) radical and \(a\) active derivatives, with \(b+5+a+2m=13\). An odd \(b\) uses one active Clifford vector of nonzero square, whose left multiplication on the active factor is invertible on this chart; an even \(b\) uses the identity. Tensor with any \(P_{3,b}\) coefficient. This proves a **linear span** statement for the relaxed chart symbols and hence passes the relaxed closure/non-exactness test by inclusion of the full reference representative. It neither constructs a single operator/input pair nor certifies a Lorentz-covariant operator.

## Exact remaining equivariant block

For each \(m=0,\ldots,4\) and \(r=13-2m\), the boost-allowed chart symbol space is
\[
 Z_m=\bigoplus_{\substack{0\le b\le3\\8-2m-b\ge0}}
 P_{3,b}\otimes\Lambda^{8-2m-b} A\otimes\Lambda^{b+5}R .
\]
The \(m=5,6\) slots have no null symbol. The **actual** global polynomial evaluation space \(X_m\subset Z_m\) is the common kernel of the nine positive-boost null-rotation generators on the transverse \(\operatorname{Spin}(9)\) invariants of \(Z_m\). To see why this is exact rather than a necessary covariance test, \(k^{\odot m}\) is the highest vector of the traceless harmonic module of highest weight \(m\omega_1\). Its value has boost \(2m\) and transverse highest weight zero. Being killed by those nine generators and being transverse invariant is precisely the full positive-root highest-vector condition of this weight. Semisimplicity then extends each such value uniquely to an intertwiner on that harmonic summand of \(\operatorname{Sym}^m V\); trace summands evaluate to zero. This identifies the evaluation space without mistaking the whole \(Z_m\) for its covariant part.

The input can be sharply reduced. Remove the active right Clifford factor with the [pinned Morita convention](constrained-construction-scalar14-operator-coordinate-contract-20260913.md). The target \(H^3(k)\) is a single active simple; its compensated transverse multiplicity is a singlet. In bare \(B^3\) parity this multiplicity is **odd**: the bosonic three-form representative has odd \(\theta\)-degree (each term has \(3+2m\)), whereas the chosen active physical simple has the bosonic \(44+84\) even. The comparison is an odd operator. Thus only the **even** compensated transverse singlets of the source multiplicity \(S_D\otimes\Lambda^8R\) contribute to this class. Their dimension is **two** by the [complete scalar \(N\)-spectrum](constrained-construction-scalar14-sl2-compression-audit-20260913.md): one \(N=8\) invariant in the first-factor 44 block and one in the 84 block, none in the 128 block. All other irreducible types stay outside the physical multiplicity under a covariant extraction. Semisimplicity allows this projection also on the exacts and on sums of images. This is a Morita reduction of the one \(84\) test, not a replacement of the transverse three-form by a physical scalar component.

The incoming exact and outgoing closure panels lie in the same finite band \(N=13+b\), since \(d\) has combined character \(+1\). At degree \(g=2,3,4\) use
\[
 Y_g=\bigoplus_{0\le b\le\min(g,3)}
 P_{g,b}\otimes \operatorname{Cl}(A)\otimes\Lambda^{13+b}R
 \quad\text{at character }g-6 .
\]
The \(d\) active term raises \(g\) with \(b,N\) fixed; its radical term raises \(g,b,N\) together. On removing the active right Clifford factor take compensated transverse singlets, with even/odd/even parity at \(g=2,3,4\), respectively. Let \(u_{44},u_{84}\) denote the two source singlets and \(v_{\rm phys}\) the corresponding physical cohomology representative in the target Morita corner.

The unresolved tensor block is the pair of evaluations
\[
 x\longmapsto (x\,u_{44},\,x\,u_{84}),\qquad
 x\in X=\bigoplus_{m=0}^{4} X_m,
\]
in the degree-three invariant panel, modulo the image of the degree-two panel under \(d_2\). An exact span test is membership of \(v_{\rm phys}\) in
\[
 X u_{44}+X u_{84}+\operatorname{im}d_2 .
\]
Such membership would enforce both closure and non-exactness on the particular linear combination, since \(v_{\rm phys}\) is closed and non-exact. A single operator/input witness additionally requires a decomposable tensor in \(X\otimes\operatorname{span}(u_{44},u_{84})\) satisfying this equation; a sum can have tensor rank two. The archives provide the source singlet inventory and the finite component comparison, not the reduced null-rotation kernels joined to this two-column left multiplication and exact-image block. Thus the **global covariant** span remains untested, despite the positive weight-only test. No large solve or GPU job was launched.
