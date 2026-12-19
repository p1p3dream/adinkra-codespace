# Exact reduced gravitino embedding family for W65

29 November 2026.

Fix the old metric in the real degree \(0/16\) pair of \(54_+\), the positive old three-form in its degree \(2/14\) pair, and the old trace embedding on \(1_-\) from the [W65 timelike construction](physical-fk-full32-spin10-w65-uniform-line-20261129.md). The two independent reduced gravitino cross equations are solvable for **every** relative phase of the positive three-form. The negative vector part has a sharp lower bound of \(5\) on its squared norm per unit old gravitino. No choice in this family removes the negative directions of the collective leakage Gram.

## Coupled row and trace normalization

In one output chirality, the metric and three-form charge products each supply one old \(144\), from opposite charge chiralities. Each three-form charge product supplies one old trace \(16\) of the paired chirality; the metric product supplies none. The other rows are the real conjugates. The negative \(10_-\) branch contains two \(144\) copies per chirality, but no old even input starts there.

The \(1_-\) trace pairing is held fixed as an actual map. With \(i_{\rm tr}\) fixed by the archived scalar-to-trace charge arrow, let \(\mathcal A z\) be the projected trace component of \(\Gamma_x z\) on the degree \(2/14\) pair, viewed as a map of the charge \(x\). The scalar Fock count gives \(\mathcal A^*\mathcal A=4I\). The equivariant trace Hom is exhausted by the indicated conjugate pair, so \(i_{A,1_-}=\mathcal A^*(i_{\rm tr}F_{\rm tr})/4\) reproduces the archived trace arrow, including its phase. The adjoint in this formula uses norm magnitudes on the negative factors. This fixes the signed three-form Gram \(-I/5\) on \(1_-\), independently of the \(54_+\) phase. The complementary positive Gram is \(7I/10\) in old three-form coordinates.

Use unit source channels and align their phase through the actual old arrow. The [literal old normalization](physical-fk-full32-w65-mixed-rs-leakage-20261129.md) gives old \(F=(\sqrt6,\sqrt{14})\). In positive Fock degree order \(1,5,9,13\) the ambient charge map is
\[
 T=\begin{pmatrix}
 1&\eta\sqrt{7/3}\\
 0&0\\
 0&0\\
 0&\sqrt{10/3}
 \end{pmatrix},\qquad |\eta|=1.
\]
Here \(\eta\) is the phase of the shared-row coefficient relative to the old arrow, and the separate degree-13 output basis absorbs its own phase. The normalized squared row magnitudes \(1,7/3,10/3\) are obtained from the archived highest-product checks with source projections \(2/6,2/14,2/14\), not by treating individual test products as unit projected source vectors. The degree-1 and degree-13 minor is nonzero for every \(\eta\): the cross equations have complex rank two and their homogeneous kernel consists of degrees \(5,9\).

## All solutions for the fixed even supports

Write the positive old-gravitino embedding as \(A=(a_1,a_5,a_9,a_{13})\) and the negative part as \(B\in\mathbb C^2\) in orthonormal coordinates for norm magnitudes. The equations are \(A^\dagger T=F\) and \(\|A\|^2-\|B\|^2=1\). They reduce to
\[
 a_1=\sqrt6,\qquad
 a_{13}=\sqrt{21/5}(1-\bar\eta),\qquad
 \|B\|^2=5+\tfrac{21}{5}|1-\eta|^2+|a_5|^2+|a_9|^2 .
\]
Thus \(a_5,a_9\) are arbitrary and \(B\) can point in any direction of the stated nonzero norm. The minimum \(5\) is attained at \(\eta=1\) with \(a_5=a_9=0\), the original W65 point. Taking the conjugate coefficients on the opposite chirality using the occupation-complement real structure gives real embeddings; the two chiralities are not fit independently. The prescribed backward arrow follows from the same signed adjoint, and the fixed-charge isotropic-remainder identity follows by subtracting old bosonic closure from the full Clifford identity. It does not require the collective leakage to be isotropic.

## Phase-independent collective signature

On the mixed pair the collective leakage form is \(T^\dagger T-F^\dagger F\). Its unit-source matrix is
\[
 \begin{pmatrix}
 -5 & \sqrt{7/3}(\eta-6)\\
 \sqrt{7/3}(\bar\eta-6)&-25/3
 \end{pmatrix}.
\]
Its determinant is \(28\operatorname{Re}\eta-134/3\), in \([-218/3,-50/3]\). In particular no phase or choice of \(a_5,a_9,B\) changes its one-positive/one-negative inertia on the complex multiplicity pair, or its real \(288\)-positive, \(288\)-negative inertia. The other channels in the [complete leakage calculation](physical-fk-full32-w65-complete-leakage-gram-20261129.md) are unchanged: the pinned scalar and three-form trace maps still give the true kernel, the \(560\) branch cancellation depends only on the branch norm magnitudes, and the metric \(720\) and three-form \(1200\) Gram blocks are unchanged. Hence full Gram inertia \((4128,288,1184)\) and leakage rank \(5536\) hold on this entire family, not just the representative originally chosen.

This classification fixes the timelike even Fock supports, not arbitrary even embeddings involving other degrees or different multiplicity spaces. It does not extend the line in the boost or null directions.

[Exact receipt](../results/component_euler_action_signature_20261129/full32-w65-reduced-rs-family-exact.json) and [checker](../scripts/fk/seal_component_full32_w65_reduced_family.py).
