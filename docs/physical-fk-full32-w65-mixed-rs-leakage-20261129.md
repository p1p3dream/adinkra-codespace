# Exact mixed metric and three-form leakage in the W65 gravitino channel

29 November 2026.

The shared W65 intertwiner is not just a successful occurrence/signature assignment. Its collective metric and three-form leakage has an exact **mixed** block on the two old gamma-traceless gravitino channels. In a rationally normalized Gram convention the block has determinant \(-50/7\), so it is a true mixed-sign pair, with \(288\) positive and \(288\) negative real directions. The old trace channels have zero leakage. This is a reduced multiplicity calculation for the already constructed timelike embedding, not a new Lorentz or null lift.

## Physical three-form normalizations

At \(p=e_0\), let \(M\) be the old spatial traceless metric and \(A\) the old spatial three-form, with norms \(K_M=\tfrac14\operatorname{tr}(h^2)\) and \(K_A=\tfrac12\sum_I A_I^2\). Let \(R\) be the real \(288\)-dimensional old gamma-traceless vector-spinor, with positive old norm. The signed trace space is negative; \(|S_{\rm tr}|\) below means its norm magnitude. For the actual old charge maps, the [metric-only calculation](physical-fk-full32-w65-collective-leakage-gram-20261129.md) gave \(F_M F_M^*=6I_R\). Now the actual three-form arrows give
\[
 F_{A,R} F_{A,R}^*=14I_R,\qquad
 F_{A,\rm tr}F_{A,\rm tr}^{*_{\rm abs}}=6 I_{|S_{\rm tr}|}.
\]
The mixed old trace/R map is zero. Here \(F_{A,R}\) is the assembled map on \(C_{\rm ch}\otimes A\), not a fixed-charge map, and the stars use the positive domain norm and the indicated positive target norms.

The identities are replayed directly on all 32 archived odd-forward three-form blocks. With \(Y_j=\Gamma_j\), write the integer trace-free numerator as \(P=10I-YY^{\mathsf T}\). For each archived spatial \({\rm FB6}\) three-form block \(Z_a\), the summed literal products are
\[
 \sum_a (PZ_a)(PZ_a)^{\mathsf T}=2520P,\qquad
 \sum_a (Y^{\mathsf T}Z_a)(Y^{\mathsf T}Z_a)^{\mathsf T}=120I,\qquad
 \sum_a (PZ_a)(Y^{\mathsf T}Z_a)^{\mathsf T}=0.
\]
Accounting for \({\rm FB6}=6F\), the inverse domain metric \(2I\), \(Y^{\mathsf T}Y=10I\), and the \(-9\) kinetic on normalized old trace coordinates gives the stated coefficients. This checks the old action normalization rather than reusing the bare Euclidean rank.

## Recover the actual mixed multiplicity block

The shared W65 reduced Hom table gives one \(R\) copy from \(C_{\rm ch}\otimes M\) and one from \(C_{\rm ch}\otimes A\) as real modules, with the conjugate chiral copies matched. Choose their isometric identifications through the actual archived \(R\) arrows. Then on unit source coordinates \(x,y\) in these two copies the true old forward map into \(R\) is
\[
 F(x,y)=\sqrt6\,x+\sqrt{14}\,y .
\]

On these two source copies the full charge maps of the embedded old even fields lie entirely in the positive \(54_+\) branch. The old even vectors have no \(10_-\) component, and the scalar multiplicity branch does not contain the odd \(R\) types. In the positive branch the metric maps into the degree \(1/15\) pair. The three-form maps both into that same pair and into the distinct degree \(13/3\) pair. The common row phase is fixed by the actual old cross arrow, not by an independent choice.

The prior sealed reduced highest-vector calculation gives ambient squared norms \(1/3,1/3,10/21\) on its chosen product test vectors, with physical old \(R\) target squared norm \(2\) in each test. These product vectors are not assumed to be normalized vectors of the irreducible **source channel**. The exact ordinary coefficients above fix their projections onto it: \(2/6=1/3\) in the metric and \(2/14=1/7\) in each three-form test. Dividing the respective ambient squared norms by these projection norms gives the actual unit-channel coefficients squared
\[
 1,\qquad 7/3,\qquad 10/3 .
\]
The distinct-row three-form phase drops out of its self-pairing. Thus the ambient charge map \(T\) has positive Gram
\[
 \|T(x,y)\|^2
    =\|x+\sqrt{7/3}\,y\|^2+\tfrac{10}{3}\|y\|^2.
\]
This uses the same old embeddings and relative phase that implement the \(F\) arrows.

By the exact signed orthogonal projection, the true auxiliary Gram is \(T^\dagger T-F^*F\); in this block its quadratic form is
\[
 -5\|x+\sqrt{7/3}\,y\|^2+\tfrac{10}{3}\|y\|^2 .
\]
After rescaling the displayed three-form coordinate by \(\sqrt{3/7}\), the multiplicity matrix is the rational matrix
\[
 \begin{pmatrix}
 -5&-5\\
 -5&-25/7
 \end{pmatrix},\qquad \det=-50/7.
\]
It has one positive and one negative direction per real \(R\) coordinate. This is direct evidence that the indefinite leakage is not a diagonal signature adjustment made after fixing the arrows. Adding the 1440-dimensional metric source kernel of \(F_M\), which has no \(R\) isotypic component and has the positive metric leakage from the previous check, gives exact inertia \(1728,288,0\) on the restricted combined submodule \(C_{\rm ch}\otimes M\) plus the three-form \(R\) channel.

## Trace and remaining scope

On the old scalar trace source \(C_{\rm ch}\otimes1\), the charge image is the embedded old trace by construction. The trace isotypic in the three-form charge domain also leaks by zero: the positive \(54_+\) branch has no old spinor trace type, no old even vector starts in \(10_-\), and the only relevant trace in the scalar Fock branch is its degree \(1/15\) pair already used by the pinned old trace embedding. Thus the shared old projection captures the **whole** charge image on that channel. These two real 32-dimensional source spaces give a 64-dimensional leakage kernel. No claim is made about all other three-form irreducibles or the full collective leakage inertia.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-mixed-rs-leakage-exact.json) checks 102,400 old three-form \(R\) Gram cells, 1,024 trace Gram cells, 10,240 zero mixed cells, and the rational reduced normalization and determinant. It uses the sealed W65 phase prescription, not a new numerical fit or a sweep over all source representations. The exact line, failed fixed-gauge Lorentz lift, and independent null-spectrum restrictions remain distinct.
