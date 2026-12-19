# The inner W65 three-form degree pair also solves the gravitino equations

29 November 2026.

The [outer-pair W65 calculation](physical-fk-full32-w65-reduced-gravitino-family-20261129.md) fixed the positive three-form in Fock degrees \(2/14\). Allowing its second real pair, in degrees \(6/10\), produces two new exact gravitino coupling coefficients. With the metric still in degrees \(0/16\), **every** normalized positive three-form mixture between the two pairs now solves the old gravitino cross equations. The mixed leakage remains indefinite throughout this larger family.

## New sparse exact coefficients

A highest vector in degree 6 was constructed by imposing all five simple root equations and the symmetric-tensor trace. The degree 5 and 7 target highest vectors were constructed the same way. The three rational sparse systems have \(1153,645,1466\) columns and respective ranks \(1152,644,1465\). Their nonzero counts are \(7538,3531,9203\). No full Fock operator is assembled.

In the rational bases of the checker the degree-6 highest vector has squared norm \(2695/12\). With the same charges used in the archived outer-pair cross normalization, the new entries are:

| Degree-6 three-form transition | Highest overlap | Target squared norm | Squared coefficient on the unit old source channel |
|---|---:|---:|---:|
| Contraction to degree 5 | \(385/6\) | \(77/2\) | \(14/3\) |
| Creation to degree 7 | \(1925/8\) | \(8085/16\) | \(5\) |

The unit-channel conversion multiplies the squared normalized highest overlap by \(7/5\), the positive-branch norm per unit old three-form, and divides by the archived product-input projection \(2/14=1/7\). The real degree \(6/10\) pair uses the same occupation-complement real structure and charge normalization as the outer pair. In the output chirality with positive degrees \(1,5,9,13\), the contribution from degree 10 to degree 9 is the real conjugate of the computed degree-6 creation coefficient. The two new rows therefore contribute a total squared norm of \(29/3\) for a pure inner-pair embedding.

## Exact solvability for all mixtures

Let \(\alpha,\beta\in\mathbb C\) be the normalized outer and inner coefficients, with \(|\alpha|^2+|\beta|^2=1\), choosing the convention in which the shared-row coefficient is \(\sqrt{7/3}\alpha\). The complementary components on the opposite Fock degrees are fixed by the real structure. In the positive odd multiplicity space the two unit old source columns can be written
\[
  T_M=(1,0,0,0),\qquad T_A=(\sqrt{7/3}\alpha,v),\qquad
  \|v\|^2=\tfrac{10}{3}|\alpha|^2+\tfrac{29}{3}|\beta|^2.
\]
The last three entries of \(T_A\) lie in distinct orthogonal degrees \(5,9,13\), so the measured squares suffice for \(\|v\|^2\); there is no omitted relative phase in this norm. The pinned negative scalar three-form part is still obtained from the actual trace map. The new positive degrees do not contain an old odd trace target in their multiplicity branch, so the trace and three-form norms and arrows are unchanged.

The bound \(\|v\|^2\ge10/3\) proves rank two uniformly. The old row is \(F=(\sqrt6,\sqrt{14})\). The solution of \(A^\dagger T=F\) of least positive norm is
\[
 A=\left(\sqrt6,\frac{\sqrt{14}\,(1-\bar\alpha)}{\|v\|^2}v\right).
\]
The homogeneous solutions add an arbitrary \(z\in v^\perp\) to the last three entries. Norm one in the signed space then fixes
\[
 \|B\|^2=5+\frac{14|1-\alpha|^2}{\|v\|^2}+\|z\|^2
\]
in the negative vector-multiplicity branch. This is strictly positive and can be realized in its two complex copies with the opposite chirality fixed by reality. The sharp minimum over all mixtures is \(5\), achieved at the original outer-pair point. The pure inner-pair point instead has minimum \(187/29\). The backward old arrow is again the signed adjoint in the same embedding, so the fixed-charge isotropic remainder follows from old bosonic closure.

## Mixed collective leakage cannot be removed

The determinant of \(T^\dagger T-F^\dagger F\) in unit source coordinates is
\[
 \Delta=-\frac{187}{3}+28\operatorname{Re}\alpha+\frac{53}{3}|\alpha|^2
 \ \le\ -\frac{50}{3}<0.
\]
The upper bound is attained at \(\alpha=1\). At the pure inner point \(\alpha=0\), the determinant is \(-187/3\). The mixed gravitino collective block therefore has real inertia \((288,288,0)\) for this entire larger family, independent of the chosen homogeneous gravitino components. This result does not recalculate the other three-form leakage channels for the inner pair. It does not cover changed metric Fock supports, boosts, or the physical nonzero-null spectrum.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-inner-threeform-rs-exact.json) records the sparse system sizes, squared coefficients, and sharp bounds; the [checker](../scripts/fk/seal_component_full32_w65_inner_threeform.py) reproduces it without a new branching census.
