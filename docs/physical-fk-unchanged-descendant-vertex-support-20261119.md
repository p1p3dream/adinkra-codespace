# Exact vertex support bounds for the unchanged matter descendant

19 November 2026. The unchanged descendant and literal ordinary curls imply the following identities over arbitrary central coefficient modules, including origin-supported nonflat bases. With \(q=p^2\) and \(\mathfrak m=(p_0,\ldots,p_{10})\),
\[
\mathfrak m^2 q R_\psi=0,\qquad \mathfrak m^3 qG_4=0.
\]
In particular \(q^2R_\psi=0\) and \(q^3G_4=0\). The bounds do not assert \(qR_\psi=qG_4=0\) at the vertex or assert unsaturated Euler equations there.

## Covariant identification of the second prolongation

The [full-curvature prolongation](physical-fk-unchanged-descendant-origin-20261119.md#first-full-curvature-prolongation-without-a-momentum-chart) used all eleven independent momenta and found 55 additional constraints per Clifford sector modulo exterior closure. The literal rational replay now identifies the entire row space of those constraints. For \(X=T R_\psi\), the gamma trace of the spinor two-form, they are precisely
\[
\Pi_{\rm sym,\gamma\text{-}tf}(p\odot X)=0,
\]
not the ordinary Rarita Euler equation or its curl. Here \(p\odot X\) has entries \(p_aX_b+p_bX_a\), and the projection kills the symmetric Clifford insertions \(\gamma_a Y_b+\gamma_bY_a\). If \(\tau\) denotes gamma trace of a symmetric spinor tensor, then \(\tau(\gamma\odot Y)=13Y-WTY\); the complementary projector is computed using \((13-WT)^{-1}=(1+WT/2)/13\) on spinor one-forms.

The rational row calculation finds rank 165 for closure and rank 220 after the auxiliary derivatives have been eliminated, per sector. Direct substitution verifies that the symmetric gamma-traceless rows lie in their span and contribute exactly 55 independent rows modulo closure. The equality of spans is transported by the same exact five Spin rotations that cover all 32 sectors. All equations here are consequences of the descendant without dividing by any momentum component. Replacing the second prolongation by the curl of the ordinary Rarita equation would be incorrect: the latter has the same dimension modulo closure but a different row space.

## Finite support from the actual symmetric symbol

Write \(X=X_0+W\sigma\), with \(TX_0=0\). Since \(p\odot W\sigma\) is already a symmetric Clifford insertion, the equation depends only on \(X_0\). Multiply it by every monomial of degree three and also impose the constant trace equation on each degree-four monomial. In the exact signed Clifford grading there are \(11\binom{14}{4}=11{,}011\) formal degree-four input slots per sector. The matrix of the preceding constraints has **19,877 rows and rank 11,011** at primes 257 and 509 on the 4090. The rank is exact in characteristic zero by full column capacity. No assumption of field-valued solutions is needed: each individual coefficient row for \(p_{i_1}\cdots p_{i_4}X_0\) is a rational linear combination of the original rows. Thus \(\mathfrak m^4X_0=0\) over any coefficient module. The largest device elimination took about 1.5 seconds, excluding staging.

## Return to the ordinary curvatures

Use \(P=\slashed p\), \(E=p\wedge\), and \(I=\iota_{p^\sharp}\). Literal spinor curls give
\[
P R_\psi=E X,\qquad P T X=2 I X.
\]
With \(\sigma=TX/11\), the second identity gives \(P\sigma=2IX_0/9\). The Clifford anticommutator implies \(E P W=-E W P\), since \(\{P,W\}=2E\) and \(E^2=0\). Therefore
\[
qR_\psi = E\big(P X_0-\tfrac{2}{9}W I X_0\big).
\]
Every term has two powers of momentum multiplying \(X_0\), proving \(\mathfrak m^2 qR_\psi=0\). Multiplying the original descendant by any coefficient in \(\mathfrak m^2 q\) now makes every derivative of \(G_4\) zero. The eleven independent linear anticommutator coefficients generate the momentum ideal, which gives \(\mathfrak m^3 qG_4=0\). An independent literal replay checks the three spinor-curl identities coefficientwise on all 23,232 momentum-pair and potential basis combinations.

The [exact replay](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/global-vertex-support-20261119/sealed.json) binds the two-prime rank evidence, covariance and original rational row space. The independent direct test after substituting \(R_\psi=p\wedge\psi\) still leaves all 1,760 rows of \(qR_\psi\) independent modulo those second-prolongation consequences. This is an exact limit of that calculation, **not** a counterexample to the full unsaturated descendant. The new bound is a uniform, global restriction on possible origin-supported matter. It does not produce the missing frozen off-shell physical map or ordinary matter gauge lifts.

The [complete low-degree row-module calculation](physical-fk-vertex-obstruction-module-20261119.md) now fixes the Hilbert function and shows that the first momentum multiples of \(qR_\psi\) still span 320 nonzero classes in the literal second-prolongation quotient. The [two uncurled relations on the compensated corrected line](physical-fk-corrected-line-arbitrary-origin-20261119.md) impose a different, stronger condition and imply single-\(p^2\) annihilation of both matter curvatures even over nonuniform bases.
