# The selected physical module is a nonsplit quotient of normal torsion

There is an exact description of where the genuine mass-shell modes go
when the selected full physical equation system is imposed over the
polynomial momentum ring. The resulting sequence splits locally as
central modules but **does not split as right-superderivative modules**.
This is about the actual unchanged source and the actual selected
equation complex, not a hook diagnostic or an ansatz for gauge fixing.

Let \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), and let \(F:H\to P\)
be the literal ordinary curvature extraction on the frozen
\(H_{320}\oplus\Psi\) source. Take \(P\) to be the free ambient ordinary
PBW curvature tensors. Let \(E:P\to Q\) be the selected equations:
ordinary Bianchi and Euler equations, the unchanged matter descendant,
and the additional polynomial metric selector on curls. The construction
of \(E\) does not use a momentum chart. The coefficient modules of
\(H,P,Q\) are central-free. Since the selected polynomial curvature
kernel vanishes on the nonnull open set, \(E\) is injective over \(R\).
Set \(C_f=\operatorname{coker} f\) and \(C_f[q]=\operatorname{Ann}_{C_f}(q)\).

## Exact identification and normal support

For any central coefficient module \(B\), the free presentation
\(0\to P\xrightarrow{E}Q\to C_E\to0\) gives
\[
 \ker(E\otimes_R B)\simeq\operatorname{Tor}_1^R(C_E,B).
\]
For \(B=R/(q^n)\) this is \(C_E[q^n]\), with the usual degree shift
if the modules are graded. By the
[global simple-support calculation](physical-fk-frozen-global-selected-null-surjectivity-20261119.md#the-complete-selected-solution-on-every-polynomial-normal-thickening),
the solution over \(R/(q^n)\) is exactly the image of the reduced-shell
solution under multiplication by \(q^{n-1}\). On the standard
two-term resolutions this coefficient map is multiplication by
\(q^{n-1}\) in degree zero and identity in degree one. Therefore
\[
   C_E[q^n]=C_E[q]\quad(n\ge1),\qquad
   C_E[q]\simeq\mathcal T,
\]
where \(\mathcal T\) is the global selected physical curvature module
on the exact shell. This identifies the full \(q\)-power torsion of
the ambient equation cokernel, including its behaviour at the
polynomial vertex. It makes no corresponding claim about torsion of
\(C_F\) or about jets annihilated only by other polynomials.

The [ambient cokernel continuation](physical-fk-frozen-physical-cokernel-total-torsion-20261120.md) proves that this is all central torsion of \(C_E\), that it is not a right-PBW summand at any mass-shell prime, and that it is not even a central summand at the vertex. This is a different short exact sequence from the source-to-equations torsion sequence below.

## The actual source gives an extension of that torsion

Injection of \(E\) gives
\(0\to C_F\xrightarrow{E}C_{EF}\to C_E\to0\).
The verified global polynomial-shell surjectivity of \(F\) onto
\(\mathcal T\) yields the exact sequence
\[
    0\longrightarrow C_F[q]\longrightarrow C_{EF}[q]
      \longrightarrow C_E[q]\longrightarrow 0.
\]
Indeed, for a torsion class represented by \(b\in Q\), write \(qb=Ea\).
The reduced \(a\) is a physical curvature, so the actual source
gives \(a=Fx+qz\). The class of \(b-Ez\) then lifts the original
class and is annihilated by \(q\) in \(C_{EF}\).
Since \(\mathcal T\) is locally free over the shell at a nonzero
null point, this sequence splits there as a sequence of central
shell modules. The [global central nonsplitting proof](physical-fk-frozen-central-null-nonsplitting-20261120.md) now shows that there is no split over the polynomial shell, at its vertex local ring or completion, or over the whole punctured cone. The literal Maxwell and Rarita potential readouts detect this obstruction even without right linearity.

## Why a right-PBW splitting is impossible

The map sending a reduced source column \(x\bmod q\) with
\(EFx=0\bmod q\) to \([EFx/q]\) identifies
\[
 C_{EF}[q]\simeq
 \frac{\ker(EF\bmod q)}{\operatorname{im}(\ker F\to H/qH)} .
\]
Division by \(q\) here is an exact operation on the divisible
residual, not an inverse-momentum operator on fields. The formula
follows because the residual class is unchanged if \(x\) changes
by \(qy\), and it is zero exactly if \(x-qy\in\ker(EF)=\ker F\)
for some \(y\). Under this identification the right-hand arrow in
the torsion sequence is the actual frozen curvature extraction on
the shell.

Suppose a right-PBW section existed over the shell, or locally near
the pinned nonzero null point. Specialize the section there. The
target shell module specializes to the fibre solution module:
the covariant equations have constant rank on the nonzero null
orbit, and the fibre space has dimension 256 on the regular
carrier. Evaluating representatives defines a map from the
specialized numerator quotient to the selected fibre source
modulo the evaluated \(\ker F\). This evaluation is well-defined
even without assuming the source kernel commutes with base change.
Every evaluated \(\ker F\) element preserves literal \(A_3\), by
the [strict polynomial kernel theorem](physical-fk-frozen-ordinary-kernel-factorization-20261119.md).
The proposed section would therefore give a right-PBW section of
the selected null curvature after quotienting only by shifts that
preserve literal \(A_3\). The
[mandatory lower-tail obstruction](physical-fk-frozen-null-gauge-quotient-nonsplitting-20261119.md)
rules out that section. This proves nonsplitting of the exact
torsion sequence even locally as a right-PBW sequence.

The nontrivial shell modes thus have an exact source-to-target
presentation without forming a right-invariant embedded
supermultiplet in this quotient. This does not show that a
different source or a quotient by new matter gauges is impossible.

[Bound shell, strict-kernel, and nonsplitting receipts](../results/fk_eq40_20261031/physical-fk-frozen-selected-equation-torsion-extension-20261120/).
