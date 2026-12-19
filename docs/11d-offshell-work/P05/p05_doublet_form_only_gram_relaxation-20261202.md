# P05: the metric-input relaxation does not force the first two odd squares to conflict

The [fixed Dirac-dressed row](p05_doublet_dirac_quadratic_odd_square-20261202.md) remains excluded. To ask whether **every** ordinary quadratic row that leaves the metric sector untouched already fails the same comparison, remove all candidate-dependent form equations from the mixed tuple test. On the resulting universal necessary relaxation, the charge 0/1 comparison passes. The earlier conflict cannot be inferred from the unchanged metric inputs alone.

## Universal restricted equations

At pure time use the unchanged \(44|80\) old gauge quotient before Euler equations. Its \(12\) metric inputs and \(32\) form inputs are verified from the raw signed supports. Keep the archived forward and reciprocal arrows. Keep also the old paired Hessian normalization, relative scales \(1/2,1,-2\) for metric, form and fermion, so the literal form scale is unchanged. The old mixed Ward identities and boson squares are checked for all eight charges on this ray.

For any quadratic added rows \(E_i\) supported only on ordinary form inputs, \(E_i|_M=0\) on the metric subspace \(M\). Thus every auxiliary-boson row of a putative solution obeys all
\[
 D_iF_j|_M+D_jF_i|_M=0,\qquad 0\le i\le j<8 .
\]
There is no assumption about the unspecified form rows, their number, or the coefficients \(P_i\) on active auxiliary fermions. The \(P_iE_j+P_jE_i\) terms vanish in this restriction. Dropping all remaining form equations makes the resulting \(D\)-tuple space an upper relaxation for any such candidate, not the tuple space of a new model.

The matrix is \(432\times640\). Both roots of \(i\) at each of 65521 and 65537 give rank 362. The 278 recovered kernel vectors are exactly checked over \(\mathbf Q(i)\) and independent by their free-coordinate identity block. Therefore they give the complete relaxed basis. The opposite signed basis is its conjugate, verified in the opposite mixed equations. Every charge's projection \(V_i\) onto its 80 old fermion coordinates has rank 68.

## Exact comparison of charges 0 and 1

In the sign convention of the fixed-row certificate, the required paired forms on the evaluation images are induced by \(-K_F(4I-F_iB_i)\). On each of charges 0 and 1 the rank-36 defect factors on both sides through the projected rank-68 row spaces. The positive evaluation images intersect in dimension **12**, and the corresponding negative images are their conjugates. The difference between the two prescribed pairings on this common rectangle is **exactly zero**.

This checks feasibility of the first two leading diagonal equations in the unrestricted common-matrix relaxation, not just the dimensions of their domains. For two subspaces, the intersection of their tensor-square constraint spaces is the tensor product of the two opposite-sign intersections, as seen by choosing bases adapted to both intersections separately. Equality on that rectangle lets the two prescribed bilinear restrictions extend to one common bilinear on the relaxed tuple spaces. No positivity or field-count assumption is made.

Thus the charge 0/1 test does **not** exclude arbitrary quadratic form-only responses under the stated old-arrow, gauge and regular Ward assumptions. The fixed Dirac-dressed row still fails because its full mixed tuple equations give a different overlap and incompatible values. The other leading squares, polarized pairs, form-supported response equations, auxiliary brackets and any action realization were not tested in this relaxed comparison. No new field fit or finite-tilt test was started.

[Checker](../../../scripts/offshell11/p05_doublet_form_only_gram_relaxation.py) and [exact receipt](p05_doublet_form_only_gram_relaxation-20261202.json). Receipt SHA-256: 9a8e24a83ab1d9450c17c68e16163ae6d2619b28b2fb9eebf9d67db470f7e8ca (byte-identical local replay).
