# Specialization of the integral null-wave inclusion is zero

Let \(A\) be the local **ambient** momentum ring at the vertex,
\(\mathfrak m\) its maximal ideal, \(k=A/\mathfrak m\), and
\(R=A/(\delta)\). Throughout this argument \(E\xrightarrow D S\)
is the actual selected reflexive pair, not a raw presentation.
The [accepted extension](../p05_117_matched_origin_extension_review_20261208.md)
gives injective \(D\), the factorization \(DB=BD=\delta\),
and \(C=\operatorname{coker}D\) killed by \(\delta\).
Write \(Y=D(E)\subset S\).

## The only graded input

Before localization, each rotation tower of \(C\) is given the
independent shift putting its generator degree at zero. The
[linear ambient resolution](README.md) gives a free cover
\(F_0\to C\) whose kernel \(K_0\) is generated in degree one
on every shifted tower. Since \(\delta C=0\) and \(\delta\)
has degree two, multiplication by \(\delta\) on each free
generator lands in \((K_0)_2=A_1(K_0)_1\). Consequently
\[
 \delta F_0\subset \mathfrak m K_0.
\]
This is an inclusion of modules, so it persists on localizing
at the vertex or inverting the spread denominator \(b(\delta)\).
In the localized cover write \(F,K\). Neither \(E\) nor \(S\)
requires a graded presentation or a homogeneous lift for the
next step. Rescaling \(\delta\) by a unit would preserve the
inclusion.

## Apply to the actual selected pair

Choose any \(A\)-linear lift \(\ell:F\to S\) of the cover
through \(S\to C\); freeness of \(F\) suffices. Then
\(\ell(K)\subset Y\) and \(S=\ell(F)+Y\), so
\[
 \delta S\subset \ell(\delta F)+\delta Y
              \subset \ell(\mathfrak m K)+\mathfrak m Y
              \subset \mathfrak m Y .
\]
In particular this applies to every actual section \(s\)
at the selected vertex, not just to the chosen tower
generators. By injectivity, \(D:E\to Y\) is an \(A\)-module
isomorphism taking \(\mathfrak m E\) onto \(\mathfrak m Y\).
The equality \(D B s=\delta s\) therefore gives
\(B(S)\subset\mathfrak m E\). This conclusion is independent
of the lift and of the free cover; \(B\) itself is forced by
\(DB=\delta\) and injectivity of \(D\).

## Naturality and what vanishes

The integral cone map
\[
 C\longrightarrow \ker(D\otimes_A R),\qquad
 [s]\longmapsto Bs\bmod\delta E
\]
is an isomorphism. It is well defined by \(BD=\delta\);
if \(D e=\delta s=D B s\), injectivity gives the inverse
surjectivity assertion. It also describes the natural
connecting map for the exact sequence \(0\to E\to S\to C\to0\)
after tensoring with the two-term free resolution of \(R\).
Reduction from \(R\) to \(k\) induces a natural comparison
\[
 C/\mathfrak m C \;=\;\ker(D\otimes_A R)\otimes_R k
       \longrightarrow \ker(D\otimes_A k)
       \subset E/\mathfrak m E .
\]
The preceding inclusion proves this comparison is identically
zero. Equivalently the map
\(\operatorname{Tor}^A_1(C,R)\to\operatorname{Tor}^A_1(C,k)\)
induced by \(R\to k\) is already zero: on the free cover
a cycle represented by \(f\) maps to the first relation
class of \(\delta f\) in \(K/\mathfrak m K\), which vanishes.
An overall convention for the sign of the connecting map
does not affect either statement.

Although \(C/\mathfrak m C\) has dimension 731,105, its
image in the underived vertex kernel is zero. This does not
make \(C/\mathfrak m C\) zero, and does not show the underived
kernel itself is zero. That kernel is the image of
\(\operatorname{Tor}^A_1(C,k)\to E/\mathfrak m E\) and needs a
separate calculation. Nor does this calculate the cohomology
of the raw gauge complex specialized at momentum zero.

This deduction uses the true image \(Y=D(E)\), the actual
factorization of the selected prolongation, and the previously
proved first linear syzygies. No ordinary representative was
used in place of a selected lift, and no physical read was run.
